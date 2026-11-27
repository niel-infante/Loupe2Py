import io
import json
import tempfile

import numpy as np
import pytest
import scipy.sparse
from PIL import Image

import cloupe_extract.extract as extract_module
from cloupe_extract.extract import (
    UnvalidatedFormatVersionError,
    _cellseg_positions_from_geojson,
    _fmt_num,
    _polygon_centroid,
    _ragged_polygon_centroids,
    _select_pyramid_level,
    _spot_diam_from_index,
    _spot_diam_from_spatial,
    check_format_version,
    estimate_image_memory,
    exclude_synthetic_totals,
    extract_cloupe,
    get_cellseg_projection,
    get_embeddings,
    get_spatial_projection,
    in_secondary_analysis,
    parse_array_position,
    read_cloupe,
    read_clusterings,
    read_provenance,
    stitch_tiles,
    target_image_size,
    write_cloupe_data,
)
from cloupe_extract.model import CloupeData, Labels


# ---------------------------------------------------------------------------
# parse_array_position
# ---------------------------------------------------------------------------

def test_parse_array_position_parses_hd_barcode_exactly():
    ar, ac = parse_array_position("s_008um_00269_00526-1", pxl_row=9999, pxl_col=9999, bin_px=1)
    assert (ar, ac) == (269, 526)


def test_parse_array_position_ignores_pixel_args_when_barcode_matches():
    # The whole point of barcode parsing is that it's exact regardless of
    # (potentially pixel-origin-shifted) pixel coordinates.
    ar1, ac1 = parse_array_position("s_016um_00001_00002-1", pxl_row=0, pxl_col=0, bin_px=1)
    ar2, ac2 = parse_array_position("s_016um_00001_00002-1", pxl_row=99999, pxl_col=99999, bin_px=1)
    assert (ar1, ac1) == (ar2, ac2) == (1, 2)


def test_parse_array_position_falls_back_to_pixel_rounding_for_non_hd_barcode():
    ar, ac = parse_array_position("cellid_000000001-1", pxl_row=17.6, pxl_col=8.4, bin_px=2.0)
    assert (ar, ac) == (round(17.6 / 2.0), round(8.4 / 2.0))


def test_parse_array_position_returns_zero_zero_without_bin_px_or_hd_barcode():
    ar, ac = parse_array_position("cellid_000000001-1", pxl_row=17.6, pxl_col=8.4, bin_px=None)
    assert (ar, ac) == (0, 0)


# ---------------------------------------------------------------------------
# check_format_version
# ---------------------------------------------------------------------------

class _FakeCloupe:
    def __init__(self, header, index_block):
        self.header = header
        self.index_block = index_block


def test_check_format_version_no_warnings_for_known_good_versions():
    cl = _FakeCloupe(
        header={"version": "9.0.0"},
        index_block={
            "Runs": [{"FormatVersion": "3.0.0"}],
            "Matrices": [{"FormatVersion": "6.3.0"}],
            "Projections": [{"FormatVersion": "4.1.0"}],
        },
    )
    result = check_format_version(cl)
    assert result["warnings"] == []
    assert result["versions"]["container"] == "9.0.0"


def test_check_format_version_warns_on_unrecognized_versions():
    cl = _FakeCloupe(
        header={"version": "10.0.0"},
        index_block={
            "Runs": [{"FormatVersion": "3.0.0"}],
            "Matrices": [{"FormatVersion": "99.9.9"}],
            "Projections": [{"FormatVersion": "4.1.0"}, {"FormatVersion": "5.0.0"}],
        },
    )
    result = check_format_version(cl)
    assert any("container" in w for w in result["warnings"])
    assert any("matrix" in w for w in result["warnings"])
    assert any("projection" in w for w in result["warnings"])
    # the known-good run/one projection version shouldn't be flagged
    assert not any("run" in w for w in result["warnings"])


def test_check_format_version_handles_missing_sections():
    cl = _FakeCloupe(header={"version": "9.0.0"}, index_block={})
    result = check_format_version(cl)
    assert result["versions"]["run"] is None
    assert result["versions"]["matrix"] is None
    assert result["versions"]["projection"] == []


# ---------------------------------------------------------------------------
# extract_cloupe() -- version_check gate (raises by default, opt out with
# version_check=False; the caller then owns the risk, not the library)
# ---------------------------------------------------------------------------

class _FakeCloupeUnrecognizedVersion(_FakeCloupe):
    """A stand-in for _vendor.cloupe.Cloupe reporting an unvalidated version.

    matrices=[] lets a version_check=False run prove it got *past* the
    version gate (it fails later, on `cl.matrices[0]`, with an ordinary
    IndexError -- not UnvalidatedFormatVersionError) without needing a full
    fake matrix/barcode pipeline just to test this one control-flow branch.
    """

    def __init__(self):
        super().__init__(
            header={"version": "10.0.0"},
            index_block={
                "Runs": [{"FormatVersion": "3.0.0"}],
                "Matrices": [{"FormatVersion": "6.3.0"}],
                "Projections": [{"FormatVersion": "4.1.0"}],
            },
        )
        self.matrices = []


def test_extract_cloupe_raises_by_default_on_unvalidated_version(monkeypatch):
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=True: _FakeCloupeUnrecognizedVersion())
    with tempfile.TemporaryDirectory() as outdir:
        with pytest.raises(UnvalidatedFormatVersionError, match="container"):
            extract_cloupe("fake.cloupe", outdir)
        # Provenance survives the failure: the caller can still see exactly
        # what was detected, even though extraction refused to proceed.
        with open(f"{outdir}/format_info.json") as f:
            fmt_info = json.load(f)
        assert any("container" in w for w in fmt_info["warnings"])


def test_extract_cloupe_version_check_false_proceeds_past_the_gate(monkeypatch):
    # The fake has no matrix data, so extraction fails somewhere after the
    # gate; what matters is that it is NOT the version-gate error.
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=True: _FakeCloupeUnrecognizedVersion())
    with tempfile.TemporaryDirectory() as outdir:
        with pytest.raises(Exception) as excinfo:
            extract_cloupe("fake.cloupe", outdir, version_check=False)
        assert not isinstance(excinfo.value, UnvalidatedFormatVersionError)
        assert isinstance(excinfo.value, (KeyError, IndexError))


# ---------------------------------------------------------------------------
# get_cellseg_projection -- regression test for the diagonal-collapse bug
# (Centers is struct-of-arrays: all x values then all y values, NOT
# interleaved (x,y) pairs -- see the comment above the .reshape(2, n_cells).T
# call in get_cellseg_projection() for the full story).
# ---------------------------------------------------------------------------

class _FakeCloupeCellSegs:
    """Minimal fake supporting only what get_cellseg_projection() touches."""

    def __init__(self, index_block, n_barcodes, blocks, barcodes=None):
        self.index_block = index_block
        barcodes = barcodes or [f"cellid_{i:09d}-1" for i in range(n_barcodes)]
        self.matrices = [{"BarcodeCount": n_barcodes, "Barcodes": barcodes}]
        self._blocks = blocks  # {(start, end): bytes}

    def read_block(self, start, end, as_json=False, verbose=False):
        return self._blocks[(start, end)]


def test_get_cellseg_projection_unscrambles_struct_of_arrays_centers():
    # 4 segments: segments 0,1 -> barcode 0; segments 2,3 -> barcode 1.
    # x = [10, 20, 100, 200], y = [1000, 2000, 5, 15], stored as
    # struct-of-arrays: [x0,x1,x2,x3, y0,y1,y2,y3]. If this were (wrongly)
    # read as interleaved (x,y) pairs instead, segment 0 would come out as
    # (10, 20) rather than the true (10, 1000) -- a completely different,
    # scrambled result. This is exactly the failure mode the real bug
    # produced against real files.
    x = np.array([10.0, 20.0, 100.0, 200.0])
    y = np.array([1000.0, 2000.0, 5.0, 15.0])
    centers_bytes = np.concatenate([x, y]).astype(np.float64).tobytes()
    bi_bytes = np.array([0, 0, 1, 1], dtype=np.int32).tobytes()

    centers_range = (0, len(centers_bytes))
    bi_range = (len(centers_bytes), len(centers_bytes) + len(bi_bytes))

    cl = _FakeCloupeCellSegs(
        index_block={
            "CellSegs": [{
                "MicronsPerPixel": 1.5,  # must NOT affect the result (no /mpp anymore)
                "RectCount": 4,
                "Centers": {"Start": centers_range[0], "End": centers_range[1]},
                "BarcodeIndices": {"Start": bi_range[0], "End": bi_range[1]},
            }]
        },
        n_barcodes=2,
        blocks={centers_range: centers_bytes, bi_range: bi_bytes},
    )

    result = get_cellseg_projection(cl)

    assert result["pxl_col"] == [15.0, 150.0]  # mean(10,20), mean(100,200)
    assert result["pxl_row"] == [1500.0, 10.0]  # mean(1000,2000), mean(5,15)
    assert result["bin_size_px"] is None
    assert result["microns_per_pixel"] == 1.5


# ---------------------------------------------------------------------------
# _polygon_centroid / _cellseg_positions_from_geojson / get_cellseg_projection
# GeoJSON path -- CellSegs' embedded GeoJSON is the exact cell boundary data
# SpaceRanger's own pipeline uses (confirmed byte-identical, coordinate for
# coordinate, to a real paired segmented_outputs/cell_segmentations.geojson).
# The rect-average fallback above is a coarser approximation that only covers
# ~69% of the 2 um bins SpaceRanger itself assigns to a cell on a real
# dataset checked; the true polygon centroid has no such gap and is what
# get_cellseg_projection() should prefer whenever it's available.
# ---------------------------------------------------------------------------

def test_polygon_centroid_is_area_weighted_not_a_vertex_average():
    # L-shaped hexagon: a 4x1 rectangle union a 1x2 rectangle sharing the
    # corner at (1,1). True area centroid (by decomposition into those two
    # rectangles, area-weighted): (1.5, 1.0). A naive vertex average of the
    # 6 corners gives a different point, (1.667, 1.333) -- exactly the kind
    # of bias this function exists to avoid for non-convex/irregular cells.
    ring = [[0, 0], [4, 0], [4, 1], [1, 1], [1, 3], [0, 3]]
    cx, cy = _polygon_centroid(ring)
    assert (round(cx, 6), round(cy, 6)) == (1.5, 1.0)

    naive_x = sum(p[0] for p in ring) / len(ring)
    naive_y = sum(p[1] for p in ring) / len(ring)
    assert (cx, cy) != (naive_x, naive_y)


def test_polygon_centroid_of_a_simple_square():
    ring = [[0, 0], [2, 0], [2, 2], [0, 2]]
    cx, cy = _polygon_centroid(ring)
    assert (cx, cy) == (1.0, 1.0)


def test_polygon_centroid_winding_order_does_not_flip_sign():
    # Same square, vertices listed clockwise instead of counter-clockwise --
    # the centroid must come out identical either way (numerator and
    # denominator both carry the signed area and cancel).
    ring = [[0, 0], [0, 2], [2, 2], [2, 0]]
    cx, cy = _polygon_centroid(ring)
    assert (cx, cy) == (1.0, 1.0)


def _fake_geojson_block(features):
    body = json.dumps({"type": "FeatureCollection", "features": features}).encode()
    return {"Start": 0, "End": len(body)}, {(0, len(body)): body}


def test_cellseg_positions_from_geojson_uses_true_centroid_and_matches_barcode():
    # Two cells: a plain square (cell_id 5) and the L-shape from above
    # (cell_id 12), matched to barcodes by the numeric id embedded in each
    # barcode string, not by list position.
    features = [
        {"type": "Feature", "geometry": {"type": "Polygon",
            "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2]]]},
         "properties": {"cell_id": 5}},
        {"type": "Feature", "geometry": {"type": "Polygon",
            "coordinates": [[[0, 0], [4, 0], [4, 1], [1, 1], [1, 3], [0, 3]]]},
         "properties": {"cell_id": 12}},
    ]
    geojson_field, blocks = _fake_geojson_block(features)

    class _Fake:
        def read_block(self, start, end, as_json=False, verbose=False):
            return blocks[(start, end)]

    barcodes = ["cellid_000000012-1", "cellid_000000005-1"]  # deliberately out of order
    pxl_col, pxl_row, found, boundaries = _cellseg_positions_from_geojson(
        _Fake(), geojson_field, barcodes, n_barcodes=2
    )

    assert found.tolist() == [True, True]
    assert (round(pxl_col[0], 6), round(pxl_row[0], 6)) == (1.5, 1.0)  # barcode 0 -> cell 12 (L-shape)
    assert (pxl_col[1], pxl_row[1]) == (1.0, 1.0)                       # barcode 1 -> cell 5 (square)
    # The polygons themselves, ordered by barcode index, vertices exactly as stored
    assert boundaries.barcode_index.tolist() == [0, 1]
    assert boundaries.offsets.tolist() == [0, 6, 10]
    assert boundaries.x[:6].tolist() == [0, 4, 4, 1, 1, 0]
    assert boundaries.y[6:].tolist() == [0, 0, 2, 2]


def test_get_cellseg_projection_prefers_geojson_over_rects_when_both_present():
    # cell_id 5's rect-average (below) would give a biased position; the
    # GeoJSON polygon centroid should win instead.
    features = [{"type": "Feature", "geometry": {"type": "Polygon",
                 "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2]]]},
                 "properties": {"cell_id": 5}}]
    geojson_field, geojson_blocks = _fake_geojson_block(features)

    # A single rect for the same barcode centered somewhere else entirely --
    # if the fallback fired, the result would be (100.0, 100.0), not (1, 1).
    centers_bytes = np.array([100.0, 100.0], dtype=np.float64).tobytes()  # x=[100], y=[100]
    bi_bytes = np.array([0], dtype=np.int32).tobytes()
    centers_range = (1000, 1000 + len(centers_bytes))
    bi_range = (2000, 2000 + len(bi_bytes))

    blocks = dict(geojson_blocks)
    blocks[centers_range] = centers_bytes
    blocks[bi_range] = bi_bytes

    cl = _FakeCloupeCellSegs(
        index_block={
            "CellSegs": [{
                "MicronsPerPixel": 1.0,
                "RectCount": 1,
                "Centers": {"Start": centers_range[0], "End": centers_range[1]},
                "BarcodeIndices": {"Start": bi_range[0], "End": bi_range[1]},
                "GeoJSON": geojson_field,
            }]
        },
        n_barcodes=1,
        blocks=blocks,
        barcodes=["cellid_000000005-1"],
    )

    result = get_cellseg_projection(cl)
    assert (result["pxl_col"][0], result["pxl_row"][0]) == (1.0, 1.0)


def test_get_cellseg_projection_falls_back_to_rects_for_barcodes_missing_from_geojson():
    # cell_id 5 has a GeoJSON polygon; barcode 1 (cell_id 7) does not, and
    # must fall back to its rect-average instead of being left as (0, 0).
    features = [{"type": "Feature", "geometry": {"type": "Polygon",
                 "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2]]]},
                 "properties": {"cell_id": 5}}]
    geojson_field, geojson_blocks = _fake_geojson_block(features)

    # rect 0 -> barcode 0 (cell 5, ignored since GeoJSON covers it);
    # rect 1 -> barcode 1 (cell 7, no GeoJSON entry, must use this rect).
    x = np.array([9999.0, 50.0])
    y = np.array([9999.0, 60.0])
    centers_bytes = np.concatenate([x, y]).astype(np.float64).tobytes()
    bi_bytes = np.array([0, 1], dtype=np.int32).tobytes()
    centers_range = (1000, 1000 + len(centers_bytes))
    bi_range = (2000, 2000 + len(bi_bytes))

    blocks = dict(geojson_blocks)
    blocks[centers_range] = centers_bytes
    blocks[bi_range] = bi_bytes

    cl = _FakeCloupeCellSegs(
        index_block={
            "CellSegs": [{
                "MicronsPerPixel": 1.0,
                "RectCount": 2,
                "Centers": {"Start": centers_range[0], "End": centers_range[1]},
                "BarcodeIndices": {"Start": bi_range[0], "End": bi_range[1]},
                "GeoJSON": geojson_field,
            }]
        },
        n_barcodes=2,
        blocks=blocks,
        barcodes=["cellid_000000005-1", "cellid_000000007-1"],
    )

    result = get_cellseg_projection(cl)
    assert (result["pxl_col"][0], result["pxl_row"][0]) == (1.0, 1.0)   # from GeoJSON
    assert (result["pxl_col"][1], result["pxl_row"][1]) == (50.0, 60.0)  # from rect fallback


# ---------------------------------------------------------------------------
# exclude_synthetic_totals -- regression test for the "3x inflated counts"
# bug: every .cloupe file's Matrices section appends "type_sum_<FeatureType>"
# and "genome_sum_<Reference>" rows holding each barcode's FULL total, which
# extract_cloupe() previously wrote out as if they were real genes.
# ---------------------------------------------------------------------------

def test_exclude_synthetic_totals_drops_type_and_genome_sum_rows():
    feature_ids = ["ENSG00000001", "ENSG00000002", "type_sum_Gene Expression", "genome_sum_GRCh38"]
    feature_names = ["GeneA", "GeneB", "Gene Expression Sum", "GRCh38 Sum"]
    # barcode 0: GeneA=1, GeneB=2, sums=3,3 ; barcode 1: GeneA=4, GeneB=0, sums=4,4
    csr = scipy.sparse.csr_matrix(np.array([
        [1, 4],
        [2, 0],
        [3, 4],
        [3, 4],
    ]))

    ids, names, filtered_csr, excluded = exclude_synthetic_totals(feature_ids, feature_names, csr)

    assert ids == ["ENSG00000001", "ENSG00000002"]
    assert names == ["GeneA", "GeneB"]
    assert excluded == ["type_sum_Gene Expression", "genome_sum_GRCh38"]
    assert np.array_equal(filtered_csr.toarray(), [[1, 4], [2, 0]])
    # the real per-barcode total no longer includes the synthetic rows
    assert np.asarray(filtered_csr.sum(axis=0)).ravel().tolist() == [3, 4]


def test_exclude_synthetic_totals_is_a_no_op_when_nothing_to_drop():
    feature_ids = ["ENSG00000001", "ENSG00000002"]
    feature_names = ["GeneA", "GeneB"]
    csr = scipy.sparse.csr_matrix(np.array([[1, 4], [2, 0]]))

    ids, names, filtered_csr, excluded = exclude_synthetic_totals(feature_ids, feature_names, csr)

    assert ids == feature_ids
    assert names == feature_names
    assert excluded == []
    assert np.array_equal(filtered_csr.toarray(), csr.toarray())


def test_get_cellseg_projection_drops_unassigned_segments():
    # Segment 1 has bi = -1 (unassigned); should be excluded from the
    # average for barcode 0, not crash np.bincount().
    x = np.array([10.0, 9999.0, 100.0])
    y = np.array([1000.0, 9999.0, 5.0])
    centers_bytes = np.concatenate([x, y]).astype(np.float64).tobytes()
    bi_bytes = np.array([0, -1, 1], dtype=np.int32).tobytes()

    centers_range = (0, len(centers_bytes))
    bi_range = (len(centers_bytes), len(centers_bytes) + len(bi_bytes))

    cl = _FakeCloupeCellSegs(
        index_block={
            "CellSegs": [{
                "MicronsPerPixel": 1.0,
                "RectCount": 3,
                "Centers": {"Start": centers_range[0], "End": centers_range[1]},
                "BarcodeIndices": {"Start": bi_range[0], "End": bi_range[1]},
            }]
        },
        n_barcodes=2,
        blocks={centers_range: centers_bytes, bi_range: bi_bytes},
    )

    result = get_cellseg_projection(cl)
    assert result["pxl_col"] == [10.0, 100.0]
    assert result["pxl_row"] == [1000.0, 5.0]


# ---------------------------------------------------------------------------
# stitch_tiles() -- level-selection + target-resolution regression tests.
#
# Two bugs motivated this: (1) any explicit target_level other than the
# default always allocated a canvas at the tile set's full NATIVE Dims, then
# pasted that (spatially coarser) level's tiles using the native level's
# stride -- a mostly-blank canvas with a small, wrongly-placed patch, not a
# genuine downsampled reconstruction; (2) there was no way to get anything
# smaller than native at all, a real memory/crash risk for large capture
# areas. Tiles below are small, real, solid-color PNGs so level-selection
# and placement are checkable exactly by pixel color, not just image size.
# ---------------------------------------------------------------------------

class _FakeCloupeTiles:
    """Minimal fake supporting only what stitch_tiles() touches.

    tiles: {level: {(col, row): PIL.Image}} -- one small solid-color tile
    per (level, col, row); levels need not be contiguous.
    """

    def __init__(self, dims, tile_size, tiles, tile_overlap=0):
        self._blocks = {}
        tile_dict = {}
        offset = 0
        for level, grid in tiles.items():
            for (col, row), img in grid.items():
                buf = io.BytesIO()
                img.save(buf, format="PNG")
                data = buf.getvalue()
                start, end = offset, offset + len(data)
                self._blocks[(start, end)] = data
                tile_dict[f"{level}/{col}_{row}.png"] = {"Start": start, "End": end}
                offset = end
        self.index_block = {"SpatialImageTiles": [{
            "Dims": list(dims),
            "TileSize": tile_size,
            "TileOverlap": tile_overlap,
            "Tiles": tile_dict,
        }]}

    def read_block(self, start, end, as_json=False, verbose=False):
        return self._blocks[(start, end)]


def _solid(size, color):
    return Image.new("RGB", size, color)


def test_stitch_tiles_default_call_is_unchanged_native_reconstruction():
    # Single level, target_level=None, target_size=None -- baseline: canvas
    # sized to Dims, tile pasted at the origin.
    cl = _FakeCloupeTiles(
        dims=(20, 10), tile_size=20,
        tiles={5: {(0, 0): _solid((20, 10), (255, 0, 0))}},
    )
    img = stitch_tiles(cl)
    assert img.size == (20, 10)
    assert img.getpixel((5, 5)) == (255, 0, 0)


def test_stitch_tiles_target_level_uses_that_levels_own_resolution():
    # Direct regression test for the documented bug: level 4 is a 2x2 grid
    # of 10x10 tiles (level resolution 20x20, half of native), level 5 is
    # native (40x40, one 40x40 tile). Requesting target_level=4 must return
    # a 20x20 canvas built from level 4's own tiles -- NOT a 40x40 canvas
    # (the old, native-Dims-regardless-of-level bug) with a wrongly-placed
    # small patch.
    cl = _FakeCloupeTiles(
        dims=(40, 40), tile_size=10,
        tiles={
            4: {
                (0, 0): _solid((10, 10), (255, 0, 0)),
                (1, 0): _solid((10, 10), (0, 255, 0)),
                (0, 1): _solid((10, 10), (0, 0, 255)),
                (1, 1): _solid((10, 10), (255, 255, 0)),
            },
            5: {(0, 0): _solid((40, 40), (128, 128, 128))},
        },
    )
    img = stitch_tiles(cl, target_level=4)
    assert img.size == (20, 20)  # level 4's own resolution, not native (40,40)
    assert img.getpixel((2, 2)) == (255, 0, 0)
    assert img.getpixel((12, 2)) == (0, 255, 0)
    assert img.getpixel((2, 12)) == (0, 0, 255)
    assert img.getpixel((12, 12)) == (255, 255, 0)


def test_stitch_tiles_target_size_autoselects_the_coarser_level():
    # Same 2-level fixture; ask for target_size matching level 4's own
    # resolution exactly. Must source from level 4 (cheaper: fewer, smaller
    # tiles decoded), not decode native level 5 and resize down.
    cl = _FakeCloupeTiles(
        dims=(40, 40), tile_size=10,
        tiles={
            4: {(0, 0): _solid((10, 10), (255, 0, 0)),
                (1, 0): _solid((10, 10), (0, 255, 0)),
                (0, 1): _solid((10, 10), (0, 0, 255)),
                (1, 1): _solid((10, 10), (255, 255, 0))},
            5: {(0, 0): _solid((40, 40), (128, 128, 128))},
        },
    )
    img = stitch_tiles(cl, target_size=(20, 20))
    assert img.size == (20, 20)
    assert img.getpixel((2, 2)) == (255, 0, 0)  # level-4 color, not the level-5 gray


def test_stitch_tiles_falls_back_to_nearest_coarser_available_level():
    # Sparse/non-contiguous levels {3, 4, 6} (native=6, level 5 missing).
    # Requesting a target_size that exactly matches level 4's own
    # resolution (20x20) must source from level 4 -- cheaper than decoding
    # native level 6 and resizing down, and correctly NOT level 3 (10x10),
    # which is coarser than the target and would need upsampling to reach
    # it.
    cl = _FakeCloupeTiles(
        dims=(80, 80), tile_size=10,
        tiles={
            3: {(0, 0): _solid((10, 10), (255, 0, 0))},        # level-3 res: 10x10 (too coarse)
            4: {(0, 0): _solid((10, 10), (0, 255, 0)),
                (1, 0): _solid((10, 10), (0, 255, 0)),
                (0, 1): _solid((10, 10), (0, 255, 0)),
                (1, 1): _solid((10, 10), (0, 255, 0))},        # level-4 res: 20x20 (ideal fit)
            6: {(0, 0): _solid((80, 80), (128, 128, 128))},    # native
        },
    )
    img = stitch_tiles(cl, target_size=(20, 20))
    assert img.size == (20, 20)
    assert img.getpixel((10, 10)) == (0, 255, 0)  # level-4 color, not level-3 red or level-6 gray


def test_stitch_tiles_downsample_beyond_coarsest_stored_level_still_works():
    cl = _FakeCloupeTiles(
        dims=(40, 40), tile_size=10,
        tiles={
            3: {(0, 0): _solid((10, 10), (255, 0, 0))},
            5: {(0, 0): _solid((40, 40), (128, 128, 128))},
        },
    )
    img = stitch_tiles(cl, target_size=(4, 4))
    assert img.size == (4, 4)
    assert img.getpixel((2, 2)) == (255, 0, 0)


def test_stitch_tiles_never_upsamples_past_native_on_auto_path():
    cl = _FakeCloupeTiles(
        dims=(20, 10), tile_size=20,
        tiles={5: {(0, 0): _solid((20, 10), (255, 0, 0))}},
    )
    # Request something larger than native -- must clamp to native res,
    # not attempt to fetch a level finer than the one that exists.
    img = stitch_tiles(cl, target_size=(200, 100))
    assert img.size == (20, 10)


def test_stitch_tiles_explicit_dual_params_may_upsample():
    # target_level + target_size together is a fully deliberate power-user
    # call -- upsampling is allowed here, unlike the automatic path above.
    cl = _FakeCloupeTiles(
        dims=(20, 10), tile_size=20,
        tiles={5: {(0, 0): _solid((20, 10), (255, 0, 0))}},
    )
    img = stitch_tiles(cl, target_level=5, target_size=(200, 100))
    assert img.size == (200, 100)


def test_stitch_tiles_handles_partial_edge_tile_at_non_native_level():
    # Level 4 is 2 tiles wide/tall at 10px stride but the level's own
    # resolution (per Dims/downsample) is 15x15 -- the second tile in each
    # direction is cropped, not an exact stride multiple.
    cl = _FakeCloupeTiles(
        dims=(30, 30), tile_size=10,
        tiles={
            4: {
                (0, 0): _solid((10, 10), (255, 0, 0)),
                (1, 0): _solid((10, 10), (0, 255, 0)),
                (0, 1): _solid((10, 10), (0, 0, 255)),
                (1, 1): _solid((10, 10), (255, 255, 0)),
            },
            5: {(0, 0): _solid((30, 30), (128, 128, 128))},
        },
    )
    img = stitch_tiles(cl, target_level=4)
    assert img.size == (15, 15)  # ceil(30/2), not a stride multiple
    assert img.getpixel((14, 14)) == (255, 255, 0)  # corner of the cropped tile


def test_stitch_tiles_returns_none_when_no_tiles_present():
    cl = _FakeCloupeTiles(dims=(10, 10), tile_size=10, tiles={})
    assert stitch_tiles(cl) is None


# ---------------------------------------------------------------------------
# stitch_tiles() -- Deep Zoom tile layout (TileOverlap > 0).
#
# Real .cloupe pyramids store each tile as TileSize px of its own content
# plus TileOverlap px duplicated from each existing neighbor (Deep Zoom/DZI).
# Up to 0.4.0 tiles were placed (TileSize - TileOverlap) apart, shifting
# every tile one pixel per tile index -- a drift of ~79-127 px across the
# capture area of the public CRC sample, reported by a JBT reviewer. The
# solid-color fixtures above all use TileOverlap=0, where the old and new
# placement agree, so they could never have caught it. These cut random
# noise into genuine DZI tiles, so any misplacement breaks pixel equality.
# ---------------------------------------------------------------------------

def _noise_image(w, h, seed=0):
    rng = np.random.default_rng(seed)
    return Image.fromarray(rng.integers(0, 256, size=(h, w, 3), dtype=np.uint8), "RGB")


def _dzi_tiles(level_img, tile_size, overlap):
    """Cut one pyramid level into Deep Zoom tiles: each tile is its own
    TileSize x TileSize content plus `overlap` px from each existing
    neighbor, clipped at the level's edges."""
    w, h = level_img.size
    grid = {}
    for row in range(-(-h // tile_size)):
        for col in range(-(-w // tile_size)):
            x0 = max(0, col * tile_size - overlap)
            y0 = max(0, row * tile_size - overlap)
            x1 = min(w, (col + 1) * tile_size + overlap)
            y1 = min(h, (row + 1) * tile_size + overlap)
            grid[(col, row)] = level_img.crop((x0, y0, x1, y1))
    return grid


def _dzi_pyramid(native, tile_size, overlap, max_level, n_levels):
    """{level: tiles} for the native image and n_levels-1 coarser levels,
    each level ceil(native / 2^k) in size (the DZI convention). Returns the
    tiles plus the level images themselves, for comparison."""
    w, h = native.size
    tiles, level_imgs = {}, {}
    for k in range(n_levels):
        d = 2 ** k
        img = native if k == 0 else native.resize((-(-w // d), -(-h // d)), Image.BOX)
        level_imgs[max_level - k] = img
        tiles[max_level - k] = _dzi_tiles(img, tile_size, overlap)
    return tiles, level_imgs


@pytest.mark.parametrize("overlap", [1, 2])
def test_stitch_tiles_reassembles_deep_zoom_tiles_pixel_exact(overlap):
    native = _noise_image(300, 205)
    tiles, _ = _dzi_pyramid(native, tile_size=64, overlap=overlap, max_level=9, n_levels=1)
    # Sanity-check the fixture matches the real layout: corner tile is
    # TileSize + overlap, interior tiles TileSize + 2*overlap.
    assert tiles[9][(0, 0)].size == (64 + overlap, 64 + overlap)
    assert tiles[9][(1, 1)].size == (64 + 2 * overlap, 64 + 2 * overlap)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=64, tiles=tiles, tile_overlap=overlap)
    img = stitch_tiles(cl)
    assert img.size == native.size
    assert np.array_equal(np.asarray(img), np.asarray(native))


def test_stitch_tiles_deep_zoom_coarser_level_is_pixel_exact():
    native = _noise_image(300, 205, seed=1)
    tiles, level_imgs = _dzi_pyramid(native, tile_size=32, overlap=1, max_level=9, n_levels=3)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=32, tiles=tiles, tile_overlap=1)
    img = stitch_tiles(cl, target_level=7)
    assert img.size == level_imgs[7].size == (75, 52)
    assert np.array_equal(np.asarray(img), np.asarray(level_imgs[7]))


def test_stitch_tiles_region_matches_crop_of_full_image():
    native = _noise_image(300, 205, seed=2)
    tiles, _ = _dzi_pyramid(native, tile_size=64, overlap=1, max_level=9, n_levels=1)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=64, tiles=tiles, tile_overlap=1)
    region = (37, 50, 201, 133)  # spans tile boundaries in both directions
    img = stitch_tiles(cl, region=region)
    assert np.array_equal(np.asarray(img), np.asarray(native.crop(region)))


def test_stitch_tiles_region_only_decodes_intersecting_tiles():
    native = _noise_image(300, 205, seed=3)
    tiles, _ = _dzi_pyramid(native, tile_size=64, overlap=1, max_level=9, n_levels=1)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=64, tiles=tiles, tile_overlap=1)
    reads = []
    original = cl.read_block
    cl.read_block = lambda s, e, **kw: reads.append((s, e)) or original(s, e)
    stitch_tiles(cl, region=(70, 70, 120, 120))  # inside tile (1, 1) only
    assert len(reads) == 1


def test_stitch_tiles_region_is_clipped_to_image():
    native = _noise_image(100, 80, seed=4)
    tiles, _ = _dzi_pyramid(native, tile_size=32, overlap=1, max_level=7, n_levels=1)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=32, tiles=tiles, tile_overlap=1)
    img = stitch_tiles(cl, region=(-20, 60, 50, 500))
    assert np.array_equal(np.asarray(img), np.asarray(native.crop((0, 60, 50, 80))))


def test_stitch_tiles_region_outside_image_raises():
    native = _noise_image(100, 80, seed=5)
    tiles, _ = _dzi_pyramid(native, tile_size=32, overlap=1, max_level=7, n_levels=1)
    cl = _FakeCloupeTiles(dims=native.size, tile_size=32, tiles=tiles, tile_overlap=1)
    with pytest.raises(ValueError, match="does not overlap"):
        stitch_tiles(cl, region=(200, 200, 300, 300))


# ---------------------------------------------------------------------------
# target_image_size() -- the pure px_per_bin -> (width, height) computation
# extract_cloupe() uses to drive stitch_tiles()'s target_size.
# ---------------------------------------------------------------------------

def test_target_image_size_none_px_per_bin_means_native():
    assert target_image_size((1000, 500), spot_diam=29.23, px_per_bin=None) is None


def test_target_image_size_none_img_dims_means_native():
    assert target_image_size(None, spot_diam=29.23, px_per_bin=4.0) is None


def test_target_image_size_default_downsamples_proportionally():
    w, h = target_image_size((75250, 48740), spot_diam=29.229, px_per_bin=4.0)
    # downsample_factor = 29.229/4 = 7.307; matches within rounding.
    assert abs(w - 75250 / (29.229 / 4.0)) <= 1
    assert abs(h - 48740 / (29.229 / 4.0)) <= 1
    assert w < 75250 and h < 48740  # genuinely smaller than native


def test_target_image_size_clamps_when_native_already_coarser_than_request():
    # Real case found against this project's own checked-in regression
    # fixture: spot_diam=1.72 (native bin already < 4 px), so px_per_bin=4
    # must NOT upsample -- must return native size unchanged.
    dims = (2000, 1000)
    w, h = target_image_size(dims, spot_diam=1.72, px_per_bin=4.0)
    assert (w, h) == dims


def test_target_image_size_never_returns_less_than_one_pixel():
    w, h = target_image_size((10, 10), spot_diam=29.23, px_per_bin=0.001)
    assert w >= 1 and h >= 1


# ---------------------------------------------------------------------------
# extract_cloupe() -- px_per_bin validation (checked before any file I/O,
# so no Cloupe fake is needed to exercise it)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("bad_value", [0, -1, -0.5])
def test_extract_cloupe_rejects_non_positive_px_per_bin(bad_value):
    with tempfile.TemporaryDirectory() as outdir:
        with pytest.raises(ValueError, match="px_per_bin"):
            extract_cloupe("does-not-exist.cloupe", outdir, px_per_bin=bad_value)


# ---------------------------------------------------------------------------
# _select_pyramid_level() -- the pure level-selection logic factored out of
# stitch_tiles() so estimate_image_memory() can predict the same canvas size
# without decoding tiles. These mirror stitch_tiles()'s own level-selection
# tests above (same fixtures/scenarios), just asserting on the selected
# dimensions directly instead of round-tripping through a real PIL.Image.
# ---------------------------------------------------------------------------

def test_select_pyramid_level_default_is_native():
    src_level, level_w, level_h, resize_to = _select_pyramid_level(
        40, 40, levels=[4, 5]
    )
    assert (src_level, level_w, level_h, resize_to) == (5, 40, 40, None)


def test_select_pyramid_level_autoselects_the_coarser_level():
    # Same 2-level shape as the stitch_tiles() fixtures: level 4 is half
    # native resolution (20x20 out of 40x40 native).
    src_level, level_w, level_h, resize_to = _select_pyramid_level(
        40, 40, levels=[4, 5], target_size=(20, 20)
    )
    assert (src_level, level_w, level_h) == (4, 20, 20)
    assert resize_to == (20, 20)


def test_select_pyramid_level_falls_back_to_nearest_coarser_available_level():
    src_level, level_w, level_h, resize_to = _select_pyramid_level(
        80, 80, levels=[3, 4, 6], target_size=(20, 20)
    )
    assert (src_level, level_w, level_h) == (4, 20, 20)


def test_select_pyramid_level_never_upsamples_past_native_on_auto_path():
    src_level, level_w, level_h, resize_to = _select_pyramid_level(
        20, 10, levels=[5], target_size=(200, 100)
    )
    assert (level_w, level_h) == (20, 10)
    assert resize_to == (20, 10)  # clamped, not (200, 100)


def test_select_pyramid_level_explicit_dual_params_may_upsample():
    src_level, level_w, level_h, resize_to = _select_pyramid_level(
        20, 10, levels=[5], target_level=5, target_size=(200, 100)
    )
    assert (level_w, level_h) == (20, 10)  # canvas itself is still native
    assert resize_to == (200, 100)  # but the requested resize is honored


# ---------------------------------------------------------------------------
# _spot_diam_from_spatial()
# ---------------------------------------------------------------------------

def test_spot_diam_prefers_bin_size_px():
    assert _spot_diam_from_spatial({"bin_size_px": 29.23, "microns_per_pixel": 0.5}) == 29.23


def test_spot_diam_falls_back_to_microns_per_pixel():
    assert _spot_diam_from_spatial({"bin_size_px": None, "microns_per_pixel": 0.5}) == 20.0


def test_spot_diam_falls_back_to_one_when_nothing_available():
    assert _spot_diam_from_spatial({"bin_size_px": None, "microns_per_pixel": None}) == 1.0
    assert _spot_diam_from_spatial(None) == 1.0


# ---------------------------------------------------------------------------
# estimate_image_memory() -- cheap memory-scoping estimate, no tile pixel
# data or count-matrix values ever read.
# ---------------------------------------------------------------------------

class _FakeCloupeImageEstimate(_FakeCloupe):
    """Fake supporting exactly what estimate_image_memory() touches: format
    version fields, a Spatial projection (for spot_diam), and the tile
    pyramid's index metadata -- never actual tile pixel bytes. read_block()
    deliberately raises if called at all, since a call would mean this
    "cheap" function accidentally decoded pixel data.
    """

    def __init__(self, img_dims, tile_levels, bin_size_px=29.23, mpp=0.5):
        tiles = {}
        for level in tile_levels:
            tiles[f"{level}/0_0.png"] = {"Start": 0, "End": 1}
        super().__init__(
            header={"version": "9.0.0"},
            index_block={
                "Runs": [{"FormatVersion": "3.0.0"}],
                "Matrices": [{"FormatVersion": "6.3.0"}],
                "Projections": [{"Name": "Spatial", "FormatVersion": "4.1.0",
                                  "MicronsPerPixel": mpp}],
                "SpatialImageTiles": [{
                    "Dims": list(img_dims),
                    "TileSize": 10,
                    "Tiles": tiles,
                }],
            },
        )
        self.projections = [{
            "name": "Spatial",
            "coordinates": [[0.0], [0.0], [bin_size_px]],
        }]

    def read_block(self, start, end, as_json=False, verbose=False):
        raise AssertionError(
            "estimate_image_memory() must never read tile pixel bytes"
        )


def test_estimate_image_memory_never_touches_tile_bytes(monkeypatch):
    # The fake's read_block() raises unconditionally -- if this test passes,
    # no tile pixel data was decoded for any of the default candidates.
    fake = _FakeCloupeImageEstimate(img_dims=(75250, 48740), tile_levels=[3, 4, 5, 6])
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = estimate_image_memory("fake.cloupe")
    assert len(results) == 6  # default px_per_bin has 6 candidates


def test_estimate_image_memory_native_is_uncapped_and_largest(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(75250, 48740), tile_levels=[3, 4, 5, 6])
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = {r["px_per_bin"]: r for r in estimate_image_memory("fake.cloupe")}

    native = results[None]
    assert native["image_size"] == (75250, 48740)
    assert not native["clamped_to_native"]  # None means "asked for native", not "clamped to it"

    default = results[4.0]
    assert default["image_size"][0] < native["image_size"][0]
    assert default["r_reload_peak_gb"] < native["r_reload_peak_gb"]


def test_estimate_image_memory_lower_px_per_bin_uses_less_memory(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(75250, 48740), tile_levels=[3, 4, 5, 6])
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = estimate_image_memory("fake.cloupe", px_per_bin=(16.0, 4.0, 1.0))

    r_reload = [r["r_reload_peak_gb"] for r in results]
    assert r_reload == sorted(r_reload, reverse=True)  # 16 -> 4 -> 1 strictly shrinks


def test_estimate_image_memory_clamps_when_native_already_coarser_than_request(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(2000, 1000), tile_levels=[0], bin_size_px=1.72)
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = {r["px_per_bin"]: r for r in estimate_image_memory("fake.cloupe", px_per_bin=(4.0,))}
    assert results[4.0]["clamped_to_native"] is True
    assert results[4.0]["image_size"] == (2000, 1000)


def test_estimate_image_memory_raises_on_unvalidated_version(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(100, 100), tile_levels=[0])
    fake.index_block["Matrices"] = [{"FormatVersion": "99.9.9"}]
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    with pytest.raises(UnvalidatedFormatVersionError, match="matrix"):
        estimate_image_memory("fake.cloupe")


def test_estimate_image_memory_raises_without_image_tiles(monkeypatch):
    fake = _FakeCloupe(
        header={"version": "9.0.0"},
        index_block={
            "Runs": [{"FormatVersion": "3.0.0"}],
            "Matrices": [{"FormatVersion": "6.3.0"}],
            "Projections": [],
        },
    )
    fake.projections = []
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    with pytest.raises(ValueError, match="tissue image tiles"):
        estimate_image_memory("fake.cloupe")


# ---------------------------------------------------------------------------
# Barcodes excluded from Space Ranger's secondary analysis (fixed after 0.4.0).
#
# The .cloupe stores them with an all-zero embedding row and an out-of-range
# (-1) cluster key. On the public CRC sample these are exactly the 517
# barcodes absent from the official analysis/ outputs. They used to come
# out as a fake point at UMAP (0, 0) and an "Unassigned" pseudo-cluster.
# ---------------------------------------------------------------------------

class _FakeCloupeBlocks:
    """Fake with arbitrary named blocks: read_block() returns raw bytes, or
    parsed JSON when as_json=True."""

    def __init__(self, index_block=None, projections=None, runs=None, blocks=None):
        self.index_block = index_block or {}
        self.projections = projections or []
        self.runs = runs or []
        self._blocks = blocks or {}

    def read_block(self, start, end, as_json=False, verbose=False):
        data = self._blocks[(start, end)]
        return json.loads(data) if as_json else data


def test_get_embeddings_turns_all_zero_rows_into_nan_and_skips_spatial():
    cl = _FakeCloupeBlocks(projections=[
        {"name": "UMAP", "ndim": 2, "coordinates": [[1.5, 0.0, 0.0], [2.5, 0.0, 3.0]]},
        {"name": "Spatial", "ndim": 3, "coordinates": [[0.0] * 3, [0.0] * 3, [1.0] * 3]},
        {"name": "Fiducials", "ndim": 3, "coordinates": [[0.0], [0.0], [1.0]]},
    ])
    emb = get_embeddings(cl)
    assert list(emb) == ["UMAP"]
    umap = emb["UMAP"]
    assert umap.shape == (3, 2)
    assert umap[0].tolist() == [1.5, 2.5]
    assert np.isnan(umap[1]).all()          # (0, 0) -> excluded
    assert umap[2].tolist() == [0.0, 3.0]   # a single zero coordinate is real data


def test_in_secondary_analysis_requires_nan_in_every_embedding():
    a = np.array([[1.0, 2.0], [np.nan, np.nan], [np.nan, np.nan]])
    b = np.array([[1.0, 2.0], [np.nan, np.nan], [5.0, 6.0]])
    assert in_secondary_analysis({"A": a, "B": b}, 3).tolist() == [True, False, True]
    assert in_secondary_analysis({}, 2).tolist() == [True, True]


def test_read_clusterings_returns_none_for_unassigned_keys():
    keys = np.array([0, -1, 1, 5], dtype=np.int16).tobytes()
    meta = json.dumps({"groups": ["Cluster 1", "Cluster 2"]}).encode()
    cl = _FakeCloupeBlocks(
        index_block={"Clusterings": [{
            "Name": "Graph-based",
            "Assignments": {"Start": 0, "End": len(keys), "ArraySize": 4},
            "Metadata": {"Start": 100, "End": 100 + len(meta)},
        }]},
        blocks={(0, len(keys)): keys, (100, 100 + len(meta)): meta},
    )
    assert read_clusterings(cl) == {"Graph-based": ["Cluster 1", None, "Cluster 2", None]}


def test_read_provenance_reports_what_the_file_records():
    cl = _FakeCloupeBlocks(
        index_block={"SpatialImageTiles": [{"Name": "sample_image.btf"}]},
        runs=[{
            "Name": "Visium_HD_Human_Colon_Cancer",
            "Description": "Gene expression library",
            "Metadata": {
                "RawPipelineMetadata": {"PipelineName": "SPATIAL_RNA_COUNTER_PD",
                                        "PipelineVersion": ""},
                "LoupeMetadata": {"PipelineVersion": "",
                                  "LibraryTypes": {"GeneExpression": True, "ATAC": False}},
            },
        }],
    )
    prov = read_provenance(cl)
    assert prov == {
        "sample_name": "Visium_HD_Human_Colon_Cancer",
        "description": "Gene expression library",
        "pipeline_name": "SPATIAL_RNA_COUNTER_PD",
        "pipeline_version": None,   # empty in every real file checked
        "library_types": ["GeneExpression"],
        "image_source": "sample_image.btf",
    }


def test_read_provenance_tolerates_missing_sections():
    prov = read_provenance(_FakeCloupe(header={}, index_block={}))
    assert set(prov.values()) == {None}


def test_get_cellseg_projection_leaves_cells_without_data_as_nan():
    # One rect, assigned to barcode 0; barcode 1 has no polygon and no rect.
    centers = np.array([10.0, 20.0], dtype=np.float64).tobytes()  # x0, then y0
    bi = np.array([0], dtype=np.int32).tobytes()
    cs = {
        "MicronsPerPixel": 0.5, "RectCount": 1,
        "Centers": {"Start": 0, "End": len(centers)},
        "BarcodeIndices": {"Start": 100, "End": 100 + len(bi)},
    }
    cl = _FakeCloupeCellSegs(
        {"CellSegs": [cs]}, 2,
        {(0, len(centers)): centers, (100, 100 + len(bi)): bi},
    )
    result = get_cellseg_projection(cl)
    assert result["pxl_col"][0] == 10.0 and result["pxl_row"][0] == 20.0
    assert np.isnan(result["pxl_col"][1]) and np.isnan(result["pxl_row"][1])


def test_parse_array_position_tolerates_nan_pixels():
    assert parse_array_position("cellid_000000001-1", float("nan"), float("nan"), 10.0) == (0, 0)


def test_fmt_num_writes_na_for_missing():
    assert _fmt_num(1.23456, 4) == "1.2346"
    assert _fmt_num(float("nan"), 4) == "NA"
    assert _fmt_num(None, 4) == "NA"


# ---------------------------------------------------------------------------
# read_cloupe() end to end on a complete fake file, and write_cloupe_data().
#
# Labels are deliberately hostile to CSV and type inference: commas, quotes,
# embedded newlines, leading zeros, unicode, and strings that look like NA,
# booleans or numbers. Up to 0.4.0 these went through an unquoted CSV and a
# type-inferring re-read (a JBT reviewer's pathology core has commas in its
# annotations); read_cloupe() must hand every one back exactly.
# ---------------------------------------------------------------------------

HOSTILE_LABELS = ["01", "Tumor, invasive", 'He said "hi"', "multi\nline",
                  "Ünïcødé ✓", "NA", "TRUE", "1e5", ""]


def _make_fake_full_cloupe(values=None):
    """Factory for a complete fake .cloupe: 3 HD barcodes, 3 real genes + 2
    synthetic total rows, a Spatial and a UMAP projection (barcode 2
    excluded from secondary analysis), one clustering and two user cell
    tracks."""
    barcodes = ["s_008um_00001_00002-1", "s_008um_00003_00004-1", "s_008um_00005_00006-1"]
    feature_ids = ["G1", "G2", "MT-CO1", "type_sum_Gene Expression", "genome_sum_GRCh38"]
    feature_names = ["Gene1", "Gene2", "MT-CO1", "type_sum_Gene Expression", "genome_sum_GRCh38"]
    real = np.array([[1, 0, 2], [0, 3, 0], [4, 0, 5]], dtype=np.float64)
    dense = np.vstack([real, real.sum(0), real.sum(0)])
    if values is not None:
        dense = values
    blocks, offset = {}, [0]

    def put(data):
        start = offset[0]
        offset[0] += len(data) + 10
        blocks[(start, start + len(data))] = data
        return {"Start": start, "End": start + len(data)}

    def labels_block(keys, groups):
        k = put(np.array(keys, dtype=np.int16).tobytes())
        k["ArraySize"] = len(keys)
        return k, put(json.dumps({"groups": groups}).encode())

    cl_assign, cl_meta = labels_block([1, 0, -1], ["Cluster 1", "Cluster 2", "Cluster 10"])
    t1_vals, t1_meta = labels_block([0, 1, 2], HOSTILE_LABELS[:3])
    t2_vals, t2_meta = labels_block([4, -1, 3], HOSTILE_LABELS)

    def factory(path, load_csr=True):
        cl = _FakeCloupeBlocks(
            index_block={
                "Runs": [{"FormatVersion": "3.0.0"}],
                "Matrices": [{"FormatVersion": "6.3.0", "BarcodeCount": 3,
                              "CSRValues": {"ArraySize": int((dense != 0).sum())}}],
                "Projections": [
                    {"Name": "Spatial", "FormatVersion": "4.1.0", "MicronsPerPixel": 0.25},
                    {"Name": "UMAP", "FormatVersion": "4.1.0"},
                ],
                "Clusterings": [{"Name": "Graph-based", "Assignments": cl_assign,
                                 "Metadata": cl_meta}],
            },
            projections=[
                {"name": "Spatial", "ndim": 3,
                 "coordinates": [[10.123456789, 20.5, 30.25], [100.0, 200.0, 300.0], [32.0] * 3]},
                {"name": "UMAP", "ndim": 2, "coordinates": [[1.5, 2.5, 0.0], [-1.0, 3.0, 0.0]]},
            ],
            runs=[{"Name": "FakeSample", "Metadata": {}}],
            blocks=blocks,
        )
        cl.header = {"version": "9.0.0"}
        cl.matrices = [{
            "Barcodes": barcodes, "FeatureIds": feature_ids, "FeatureNames": feature_names,
            "FeatureCount": len(feature_ids), "BarcodeCount": 3,
            "CSR": scipy.sparse.csr_matrix(dense),
        }]
        cl.next_index_block = {"CellTracks": [
            {"Name": "Pathologist, v2", "Metadata": t1_meta, "Values": t1_vals},
            {"Name": "Region", "Metadata": t2_meta, "Values": t2_vals},
        ]}
        return cl

    return factory


@pytest.fixture
def fake_cloupe(monkeypatch):
    monkeypatch.setattr(extract_module, "Cloupe", _make_fake_full_cloupe())
    return "fake.cloupe"


def test_read_cloupe_counts_are_exact_int32_csc_without_synthetic_rows(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    assert isinstance(d, CloupeData)
    assert d.counts.format == "csc" and d.counts.dtype == np.int32
    assert d.counts.toarray().tolist() == [[1, 0, 2], [0, 3, 0], [4, 0, 5]]
    assert d.feature_ids == ["G1", "G2", "MT-CO1"]
    assert d.excluded_features == ["type_sum_Gene Expression", "genome_sum_GRCh38"]
    # counts.T is the cells x genes CSR matrix AnnData wants, no copy needed
    assert d.counts.T.format == "csr" and d.counts.T.shape == (3, 3)


def test_read_cloupe_positions_are_full_precision(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    assert d.pxl_col.tolist() == [10.123456789, 20.5, 30.25]  # no 4-decimal rounding
    assert d.pxl_row.tolist() == [100.0, 200.0, 300.0]
    assert d.array_row.tolist() == [1, 3, 5] and d.array_col.tolist() == [2, 4, 6]
    assert d.has_spatial
    assert d.scalefactors["bin_size_um"] == 8.0


def test_read_cloupe_excluded_barcode_is_nan_and_unlabelled(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    assert np.isnan(d.embeddings["UMAP"][2]).all()
    assert d.in_secondary_analysis.tolist() == [True, True, False]
    assert d.clusterings["Graph-based"].values() == ["Cluster 2", "Cluster 1", None]


def test_read_cloupe_keeps_category_order_from_the_file(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    # File order, not a text sort ("Cluster 10" would sort before "Cluster 2")
    assert d.clusterings["Graph-based"].categories == ["Cluster 1", "Cluster 2", "Cluster 10"]


def test_read_cloupe_celltrack_labels_survive_exactly(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    assert list(d.celltracks) == ["Pathologist, v2", "Region"]
    assert d.celltracks["Pathologist, v2"].values() == HOSTILE_LABELS[:3]
    assert d.celltracks["Region"].values() == ["Ünïcødé ✓", None, "multi\nline"]
    assert d.celltracks["Region"].categories == HOSTILE_LABELS


def test_read_cloupe_records_provenance(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    assert d.format_info["provenance"]["sample_name"] == "FakeSample"
    assert d.format_info["warnings"] == []


def test_read_cloupe_refuses_non_integer_counts(monkeypatch):
    bad = np.array([[1.5, 0, 0], [0, 1, 0], [0, 0, 1], [1.5, 1, 1], [1.5, 1, 1]])
    monkeypatch.setattr(extract_module, "Cloupe", _make_fake_full_cloupe(values=bad))
    with pytest.raises(ValueError, match="non-negative integers"):
        read_cloupe("fake.cloupe", include_image=False, verbose=False)


def test_write_cloupe_data_labels_round_trip_through_quoted_csv(fake_cloupe, tmp_path):
    import csv as _csv
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    write_cloupe_data(d, str(tmp_path))
    with open(tmp_path / "celltracks.csv", newline="", encoding="utf-8") as f:
        rows = list(_csv.reader(f))
    assert rows[0] == ["barcode", "Pathologist, v2", "Region"]
    assert [r[1] for r in rows[1:]] == HOSTILE_LABELS[:3]
    assert [r[2] for r in rows[1:]] == ["Ünïcødé ✓", "", "multi\nline"]
    with open(tmp_path / "tissue_positions.csv", newline="") as f:
        pos = list(_csv.reader(f))
    assert pos[1][5] == "10.123456789"  # full precision on disk too


def test_write_cloupe_data_matrix_round_trips(fake_cloupe, tmp_path):
    import scipy.io as _sio
    d = read_cloupe(fake_cloupe, include_image=False, verbose=False)
    write_cloupe_data(d, str(tmp_path))
    m = _sio.mmread(str(tmp_path / "matrix.mtx.gz"))
    assert (m != d.counts).nnz == 0


def test_labels_from_keys_maps_out_of_range_to_missing():
    lab = Labels.from_keys([0, -1, 2, 5], ["a", "b", "c"])
    assert lab.codes.tolist() == [0, -1, 2, -1]
    assert lab.values() == ["a", None, "c", None]


def test_spot_diam_from_index_matches_full_path_binned(fake_cloupe):
    cl = extract_module.Cloupe(fake_cloupe)
    assert _spot_diam_from_index(cl) == _spot_diam_from_spatial(get_spatial_projection(cl)) == 32.0


def test_spot_diam_from_index_matches_full_path_cellseg():
    centers = np.array([10.0, 20.0], dtype=np.float64).tobytes()
    bi = np.array([0], dtype=np.int32).tobytes()
    cs = {"MicronsPerPixel": 0.5, "RectCount": 1,
          "Centers": {"Start": 0, "End": len(centers)},
          "BarcodeIndices": {"Start": 100, "End": 100 + len(bi)}}
    cl = _FakeCloupeCellSegs({"CellSegs": [cs]}, 1,
                             {(0, len(centers)): centers, (100, 100 + len(bi)): bi})
    cl.projections = []
    assert _spot_diam_from_index(cl) == _spot_diam_from_spatial(get_spatial_projection(cl)) == 20.0


# ---------------------------------------------------------------------------
# Vendored Cloupe._read_array() (LOCAL modification): decompresses straight
# into a preallocated buffer of the exact expected size.
# ---------------------------------------------------------------------------

import gzip as _gzip
from cloupe_extract._vendor.cloupe import Cloupe as _VendoredCloupe


def _cloupe_on_bytes(tmp_path, payload):
    path = tmp_path / "blocks.bin"
    path.write_bytes(b"\0" * 7 + payload)          # nonzero Start offset
    cl = _VendoredCloupe.__new__(_VendoredCloupe)  # skip parsing a real file
    cl.cloupe_path = str(path)
    return cl, {"Start": 7, "End": 7 + len(payload)}


def test_read_array_uncompressed(tmp_path):
    arr = np.arange(10, dtype="<u8")
    cl, info = _cloupe_on_bytes(tmp_path, arr.tobytes())
    info["ArraySize"] = 10
    assert np.array_equal(cl._read_array(info, "<u8"), arr)


def test_read_array_gzip_larger_than_one_chunk(tmp_path, monkeypatch):
    arr = np.random.default_rng(0).random(50_000)
    cl, info = _cloupe_on_bytes(tmp_path, _gzip.compress(arr.tobytes()))
    info["ArraySize"] = arr.size
    monkeypatch.setattr(_VendoredCloupe, "_READ_CHUNK", 4096)  # ~100 chunks
    out = cl._read_array(info, "<f8")
    assert out.flags.writeable and np.array_equal(out, arr)


def test_read_array_multi_member_gzip(tmp_path):
    a, b = np.arange(1000, dtype="<f8"), np.arange(1000, 2500, dtype="<f8")
    payload = _gzip.compress(a.tobytes()) + _gzip.compress(b.tobytes())
    cl, info = _cloupe_on_bytes(tmp_path, payload)
    info["ArraySize"] = 2500
    assert np.array_equal(cl._read_array(info, "<f8"), np.concatenate([a, b]))


def test_read_array_rejects_wrong_size(tmp_path):
    cl, info = _cloupe_on_bytes(tmp_path, _gzip.compress(np.arange(10, dtype="<u8").tobytes()))
    info["ArraySize"] = 11
    with pytest.raises(ValueError, match="expected"):
        cl._read_array(info, "<u8")
    info["ArraySize"] = 9
    with pytest.raises(ValueError, match="more than"):
        cl._read_array(info, "<u8")


def test_read_array_rejects_truncated_gzip(tmp_path):
    full = _gzip.compress(np.random.default_rng(1).random(5000).tobytes())
    cl, info = _cloupe_on_bytes(tmp_path, full[: len(full) // 2])
    info["ArraySize"] = 5000
    with pytest.raises((ValueError, EOFError)):
        cl._read_array(info, "<f8")


def test_read_array_many_members_is_fast(tmp_path):
    # Real .cloupe array blocks are thousands of concatenated gzip members.
    # A first version of _read_array() copied the remaining input at every
    # member boundary -- quadratic, and it hung on the real CRC file while
    # passing the 2-member test above. 5000 members must take well under a
    # second, and decode exactly.
    import time as _time
    parts = [np.arange(i * 64, (i + 1) * 64, dtype="<u8") for i in range(5000)]
    payload = b"".join(_gzip.compress(p.tobytes(), compresslevel=1) for p in parts)
    cl, info = _cloupe_on_bytes(tmp_path, payload)
    info["ArraySize"] = 5000 * 64
    t0 = _time.perf_counter()
    out = cl._read_array(info, "<u8")
    assert _time.perf_counter() - t0 < 2.0
    assert np.array_equal(out, np.arange(5000 * 64, dtype="<u8"))



def test_ragged_polygon_centroids_match_per_ring_reference():
    rng = np.random.default_rng(7)
    rings = []
    for n in rng.integers(3, 40, size=200):
        theta = np.sort(rng.uniform(0, 2 * np.pi, n))
        r = rng.uniform(5, 10, n)
        ring = np.column_stack([100 + r * np.cos(theta), 50 + r * np.sin(theta)])
        if rng.random() < 0.5:
            ring = np.vstack([ring, ring[:1]])  # closed, like real GeoJSON
        rings.append(ring)
    rings.append(np.array([[1.0, 1.0], [3.0, 3.0]]))        # degenerate: zero area
    offsets = np.concatenate([[0], np.cumsum([len(r) for r in rings])])
    flat = np.vstack(rings)
    cx, cy = _ragged_polygon_centroids(flat[:, 0], flat[:, 1], offsets)
    ref = np.array([_polygon_centroid(r) for r in rings])
    assert np.allclose(cx, ref[:, 0], rtol=0, atol=1e-9)
    assert np.allclose(cy, ref[:, 1], rtol=0, atol=1e-9)
    assert (cx[-1], cy[-1]) == (2.0, 2.0)


def test_get_cellseg_projection_returns_boundaries_only_when_asked():
    features = [{"type": "Feature", "properties": {"cell_id": 1},
                 "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2], [0, 0]]]}}]
    geojson_field, blocks = _fake_geojson_block(features)
    cs = {"MicronsPerPixel": 0.5, "GeoJSON": geojson_field}
    cl = _FakeCloupeCellSegs({"CellSegs": [cs]}, 1, blocks, barcodes=["cellid_000000001-1"])
    assert get_cellseg_projection(cl)["boundaries"] is None
    b = get_cellseg_projection(cl, include_boundaries=True)["boundaries"]
    assert b.n_polygons == 1 and b.x.tolist() == [0, 2, 2, 0, 0]


# ---------------------------------------------------------------------------
# TileReader: single tiles on demand from a real file (source for lazy,
# e.g. dask-backed, full-resolution images).
# ---------------------------------------------------------------------------

def _write_tile_file(tmp_path, tiles_by_level, dims, tile_size, overlap):
    """Write PNG tiles into one file; return a SpatialImageTiles-style dict."""
    index, offset = {}, 5
    path = tmp_path / "tiles.bin"
    with open(path, "wb") as f:
        f.write(b"\0" * offset)
        for level, grid in tiles_by_level.items():
            for (col, row), img in grid.items():
                buf = io.BytesIO(); img.save(buf, format="PNG"); data = buf.getvalue()
                f.write(data)
                index[f"{level}/{col}_{row}.png"] = {"Start": offset, "End": offset + len(data)}
                offset += len(data)
    return str(path), {"Dims": list(dims), "TileSize": tile_size, "TileOverlap": overlap,
                       "Name": "src.btf", "Tiles": index}


def test_tile_reader_reassembles_every_level_exactly(tmp_path):
    from cloupe_extract import TileReader
    native = _noise_image(300, 205, seed=11)
    tiles, level_imgs = _dzi_pyramid(native, tile_size=64, overlap=1, max_level=9, n_levels=3)
    path, tile_set = _write_tile_file(tmp_path, tiles, native.size, 64, 1)
    tr = TileReader(path, tile_set)
    assert tr.levels == [7, 8, 9] and tr.max_level == 9 and tr.name == "src.btf"
    for level, ref in level_imgs.items():
        w, h = tr.level_size(level)
        assert (w, h) == ref.size
        ncol, nrow = tr.level_grid(level)
        out = np.zeros((h, w, 3), dtype=np.uint8)
        for row in range(nrow):
            for col in range(ncol):
                t = tr.read_tile(level, col, row)
                out[row * 64: row * 64 + t.shape[0], col * 64: col * 64 + t.shape[1]] = t
        assert np.array_equal(out, np.asarray(ref)), f"level {level}"
    assert tr.read_tile(9, 99, 99) is None


def test_tile_reader_is_picklable(tmp_path):
    import pickle
    from cloupe_extract import TileReader
    native = _noise_image(70, 40, seed=12)
    tiles, _ = _dzi_pyramid(native, tile_size=32, overlap=1, max_level=7, n_levels=1)
    path, tile_set = _write_tile_file(tmp_path, tiles, native.size, 32, 1)
    tr = pickle.loads(pickle.dumps(TileReader(path, tile_set)))
    assert np.array_equal(tr.read_tile(7, 1, 0), np.asarray(native)[0:32, 32:64])


def test_read_cloupe_binned_file_has_no_cell_boundaries(fake_cloupe):
    d = read_cloupe(fake_cloupe, include_image=False, include_boundaries=True, verbose=False)
    assert d.cell_boundaries is None
