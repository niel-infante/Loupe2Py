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
    _mpp_from_index,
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
    read_feature_types,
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
# target_image_size() -- the pure um_per_px -> (width, height) computation
# read_cloupe() uses to drive stitch_tiles()'s target_size.
# ---------------------------------------------------------------------------

def test_target_image_size_none_um_per_px_means_native():
    assert target_image_size((1000, 500), mpp=0.2737, um_per_px=None) is None


def test_target_image_size_none_img_dims_means_native():
    assert target_image_size(None, mpp=0.2737, um_per_px=2.0) is None


def test_target_image_size_unknown_mpp_means_native():
    assert target_image_size((1000, 500), mpp=None, um_per_px=2.0) is None


def test_target_image_size_default_downsamples_proportionally():
    # CRC: native 0.2737 um/px; 2 um/px is a 7.31x downsample (the same image
    # the old default of 4 px per 8 um bin gave).
    w, h = target_image_size((75250, 48740), mpp=0.2737, um_per_px=2.0)
    assert abs(w - 75250 / (2.0 / 0.2737)) <= 1
    assert abs(h - 48740 / (2.0 / 0.2737)) <= 1


def test_target_image_size_is_the_same_physical_resolution_for_every_layout():
    # Same 2 um/px whatever the file's native scale (HD ~0.27, 55 um v1 ~0.73).
    for mpp, dims in ((0.2737, (75250, 48740)), (0.7267, (11291, 11757)), (0.2966, (35976, 31762))):
        w, _ = target_image_size(dims, mpp=mpp, um_per_px=2.0)
        assert abs(dims[0] * mpp / w - 2.0) < 0.01


def test_target_image_size_clamps_when_native_already_coarser_than_request():
    # Native 3 um/px, asked for 2 um/px: must NOT upsample.
    dims = (2000, 1000)
    w, h = target_image_size(dims, mpp=3.0, um_per_px=2.0)
    assert (w, h) == dims


def test_target_image_size_never_returns_less_than_one_pixel():
    w, h = target_image_size((10, 10), mpp=0.27, um_per_px=1e6)
    assert w >= 1 and h >= 1


# ---------------------------------------------------------------------------
# extract_cloupe() -- um_per_px validation (checked before any file I/O,
# so no Cloupe fake is needed to exercise it)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("bad_value", [0, -1, -0.5])
def test_extract_cloupe_rejects_non_positive_um_per_px(bad_value):
    with tempfile.TemporaryDirectory() as outdir:
        with pytest.raises(ValueError, match="um_per_px"):
            extract_cloupe("does-not-exist.cloupe", outdir, um_per_px=bad_value)


# ---------------------------------------------------------------------------
# _mpp_from_index() -- native microns per pixel from index metadata
# ---------------------------------------------------------------------------

def test_mpp_from_index_spatial_projection():
    cl = _FakeCloupe(header={}, index_block={
        "Projections": [{"Name": "UMAP"}, {"Name": "Spatial", "MicronsPerPixel": 0.2737}]})
    assert _mpp_from_index(cl) == 0.2737


def test_mpp_from_index_cellseg():
    cl = _FakeCloupe(header={}, index_block={
        "Projections": [{"Name": "UMAP"}], "CellSegs": [{"MicronsPerPixel": 0.2739}]})
    assert _mpp_from_index(cl) == 0.2739


def test_mpp_from_index_none_without_spatial_data():
    cl = _FakeCloupe(header={}, index_block={"Projections": [{"Name": "UMAP"}]})
    assert _mpp_from_index(cl) is None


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
    version fields, a Spatial projection (for MicronsPerPixel), and the tile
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
    assert len(results) == 6  # default um_per_px has 6 candidates


def test_estimate_image_memory_native_is_uncapped_and_largest(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(75250, 48740), tile_levels=[3, 4, 5, 6])
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = {r["um_per_px"]: r for r in estimate_image_memory("fake.cloupe")}

    native = results[None]
    assert native["image_size"] == (75250, 48740)
    assert not native["clamped_to_native"]  # None means "asked for native", not "clamped to it"

    default = results[2.0]
    assert default["image_size"][0] < native["image_size"][0]
    assert default["r_reload_peak_gb"] < native["r_reload_peak_gb"]


def test_estimate_image_memory_coarser_um_per_px_uses_less_memory(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(75250, 48740), tile_levels=[3, 4, 5, 6])
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = estimate_image_memory("fake.cloupe", um_per_px=(1.0, 2.0, 8.0))

    r_reload = [r["r_reload_peak_gb"] for r in results]
    assert r_reload == sorted(r_reload, reverse=True)  # 1 -> 2 -> 8 um/px strictly shrinks


def test_estimate_image_memory_clamps_when_native_already_coarser_than_request(monkeypatch):
    fake = _FakeCloupeImageEstimate(img_dims=(2000, 1000), tile_levels=[0], mpp=3.0)
    monkeypatch.setattr(extract_module, "Cloupe", lambda path, load_csr=False: fake)
    results = {r["um_per_px"]: r for r in estimate_image_memory("fake.cloupe", um_per_px=(2.0,))}
    assert results[2.0]["clamped_to_native"] is True
    assert results[2.0]["image_size"] == (2000, 1000)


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


_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def _write_csr_blocks(path, dense, member_elems=None):
    """Write `dense` as a .cloupe matrix's three CSR array blocks (uint64
    indices and pointers, float64 values) and return their index-block
    entries. Each block is followed by bytes that look like the start of
    another gzip member: a reader must stop at the block's End.

    member_elems=None: each block is two gzip members plus zero padding,
    with no member index. Otherwise the layout real files have: BGZF-style
    members of member_elems values each, BGZF's end-of-file member and zero
    padding, and an uncompressed uint64 Index [bytes per member, member
    offsets..., last offset repeated] (values and indices only; pointers
    stay uncompressed, as in real files)."""
    import gzip
    csr = scipy.sparse.csr_matrix(dense)
    arrays = {"CSRValues": csr.data.astype("<f8"), "CSRIndices": csr.indices.astype("<u8"),
              "CSRPointers": csr.indptr.astype("<u8")}
    buf, infos = bytearray(b"\0" * 5), {}
    for key, arr in arrays.items():
        raw = arr.tobytes()
        index = None
        if member_elems is None:
            half = (arr.size // 2) * arr.itemsize
            payload = gzip.compress(raw[:half]) + gzip.compress(raw[half:]) + b"\0" * 4
        elif key == "CSRPointers":
            payload = raw
        else:
            mb = member_elems * arr.itemsize
            members = [gzip.compress(raw[i:i + mb]) for i in range(0, len(raw), mb)]
            offs = np.cumsum([0] + [len(m) for m in members[:-1]])
            payload = b"".join(members) + _BGZF_EOF + b"\0" * 3
            index = np.concatenate([[mb], offs, offs[-1:]]).astype("<u8")
        infos[key] = {"Start": len(buf), "End": len(buf) + len(payload), "ArraySize": int(arr.size)}
        buf += payload + gzip.compress(b"not part of this block")
        if index is not None:
            infos[key]["Index"] = {"Start": len(buf), "End": len(buf) + index.nbytes,
                                   "ArraySize": int(index.size), "CompressionType": 0}
            buf += index.tobytes()
    path.write_bytes(bytes(buf))
    return infos


def _make_fake_full_cloupe(tmp_path, values=None):
    """Factory for a complete fake .cloupe: 3 HD barcodes, 3 real genes + 2
    synthetic total rows, a Spatial and a UMAP projection (barcode 2
    excluded from secondary analysis), one clustering and two user cell
    tracks. The count matrix is real gzip CSR blocks in a file under
    tmp_path (cl.cloupe_path), read by the same streaming code as a real
    file."""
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
    matrix_file = tmp_path / "fake_matrix.bin"
    csr_blocks = _write_csr_blocks(matrix_file, dense)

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
        cl.cloupe_path = str(matrix_file)
        cl.matrices = [{
            "Barcodes": barcodes, "FeatureIds": feature_ids, "FeatureNames": feature_names,
            "FeatureCount": len(feature_ids), "BarcodeCount": 3, **csr_blocks,
        }]
        cl.next_index_block = {"CellTracks": [
            {"Name": "Pathologist, v2", "Metadata": t1_meta, "Values": t1_vals},
            {"Name": "Region", "Metadata": t2_meta, "Values": t2_vals},
        ]}
        return cl

    return factory


@pytest.fixture
def fake_cloupe(monkeypatch, tmp_path):
    monkeypatch.setattr(extract_module, "Cloupe", _make_fake_full_cloupe(tmp_path))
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


def test_read_cloupe_refuses_non_integer_counts(monkeypatch, tmp_path):
    bad = np.array([[1.5, 0, 0], [0, 1, 0], [0, 0, 1], [1.5, 1, 1], [1.5, 1, 1]])
    monkeypatch.setattr(extract_module, "Cloupe", _make_fake_full_cloupe(tmp_path, values=bad))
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


# ---------------------------------------------------------------------------
# Multichannel fluorescence (IF) images: one tile set per channel, joined to
# SpatialImages / SpatialImageSettings by UUID; composited with each
# channel's display colour (what Loupe Browser and Space Ranger's own
# tissue_hires_image.png show). Up to 0.4.0 only channel 1 was returned.
# ---------------------------------------------------------------------------

from cloupe_extract import UnsupportedLayoutError, detect_layout, image_channels, stitch_image


def _fake_if_cloupe(gray_values, colors, channel_order=None):
    """Two- or three-channel IF fake: each channel one 8x6 tile of a
    constant gray value (stored as RGB, as real files do)."""
    blocks, offset = {}, [0]

    def put(data):
        start = offset[0]; offset[0] += len(data) + 3
        blocks[(start, start + len(data))] = data
        return {"Start": start, "End": start + len(data)}

    tile_sets, images, settings = [], [], []
    order = channel_order or list(range(len(gray_values)))
    for i, (g, c) in enumerate(zip(gray_values, colors)):
        buf = io.BytesIO(); Image.new("RGB", (8, 6), (g, g, g)).save(buf, format="PNG")
        tile = put(buf.getvalue())
        uuid = f"img-{i}"
        tile_sets.append({"Name": "if.tif", "ParentUuid": uuid, "Dims": [8, 6], "TileSize": 8,
                          "TileOverlap": 0, "Tiles": {"3/0_0.png": tile}})
        images.append({"Uuid": uuid, "Channel": order[i], "Type": "fluorescent"})
        settings.append({"ParentUuid": uuid,
                         "Contents": put(json.dumps({"colorize": c, "name": f"Ch{order[i] + 1}"}).encode())})
    return _FakeCloupeBlocks(index_block={"SpatialImageTiles": tile_sets, "SpatialImages": images,
                                          "SpatialImageSettings": settings}, blocks=blocks)


def test_image_channels_joins_sections_by_uuid_in_channel_order():
    cl = _fake_if_cloupe([10, 20, 30], ["#00ff00", "#ff0000", "#0000ff"], channel_order=[1, 0, 2])
    ch = image_channels(cl)
    assert [c["index"] for c in ch] == [0, 1, 2]
    assert [c["name"] for c in ch] == ["Ch1", "Ch2", "Ch3"]
    assert [c["color"] for c in ch] == ["#ff0000", "#00ff00", "#0000ff"]
    assert [c["tile_set"] for c in ch] == [1, 0, 2]
    assert all(c["type"] == "fluorescent" for c in ch)


def test_stitch_image_composites_channels_with_their_colours():
    # green 100 + red 50 + blue 200 -> (50, 100, 200); overlapping colours add and clip
    cl = _fake_if_cloupe([100, 50, 200], ["#00ff00", "#ff0000", "#0000ff"])
    px = np.asarray(stitch_image(cl))
    assert px.shape == (6, 8, 3) and px[0, 0].tolist() == [50, 100, 200]
    cl2 = _fake_if_cloupe([200, 200], ["#ffff00", "#ff0000"])
    assert np.asarray(stitch_image(cl2))[0, 0].tolist() == [255, 200, 0]


def test_stitch_image_brightfield_is_plain_stitch():
    cl = _FakeCloupeTiles(dims=(20, 10), tile_size=20, tiles={5: {(0, 0): _solid((20, 10), (9, 8, 7))}})
    assert np.asarray(stitch_image(cl))[0, 0].tolist() == [9, 8, 7]


def _layout_fake(barcodes, projections=("Spatial",), cellsegs=False):
    cl = _FakeCloupeBlocks(index_block={"Projections": [{"Name": n} for n in projections],
                                        **({"CellSegs": [{}]} if cellsegs else {})})
    cl.matrices = [{"Barcodes": barcodes}]
    return cl


@pytest.mark.parametrize("barcodes,projections,cellsegs,expected", [
    (["s_008um_00001_00002-1", "s_008um_00003_00004-1"], ("UMAP", "Spatial"), False, "visium_hd_bins"),
    (["cellid_000000001-1", "cellid_000000002-1"], ("UMAP",), True, "visium_hd_cells"),
    (["AAACAAGTATCTCCCA-1", "AAACACCAATAACTGC-1"], ("tsne", "UMAP", "Spatial"), False, "visium_spots"),
    (["AAACAAGTATCTCCCA-1", "AAACAAGTATCTCCCA-2"], ("UMAP", "Spatial"), False, "multi_library"),
    (["AAACAAGTATCTCCCA-1"], ("UMAP",), False, "non_spatial"),
])
def test_detect_layout(barcodes, projections, cellsegs, expected):
    assert detect_layout(_layout_fake(barcodes, projections, cellsegs))[0] == expected


# 16-mers on no known slide type (the 55 um refusal), and real Visium v1 slide
# barcodes (recognised from the v1 grid table).
_UNKNOWN_SPOTS = ["ACGTACGTACGTACGT-1", "TTTTCCCCGGGGAAAA-1", "GATTACAGATTACAGA-1"]
_V1_SPOTS = ["AAACAAGTATCTCCCA-1", "AAACACCAATAACTGC-1", "AAACAGAGCGACTCCT-1"]


def _patch_barcodes(monkeypatch, tmp_path, barcodes):
    factory = _make_fake_full_cloupe(tmp_path)

    def patched(path, load_csr=True, _f=factory, _b=barcodes):
        cl = _f(path, load_csr)
        cl.matrices[0]["Barcodes"] = _b
        return cl
    monkeypatch.setattr(extract_module, "Cloupe", patched)


def test_read_cloupe_refuses_multi_library_and_unknown_55um_slides(monkeypatch, tmp_path):
    for barcodes, match in [(["AAACAAGTATCTCCCA-1", "AAACAAGTATCTCCCA-2", "AAACACCAATAACTGC-1"], "aggr"),
                            (_UNKNOWN_SPOTS, "not on a slide type")]:
        _patch_barcodes(monkeypatch, tmp_path, barcodes)
        with pytest.raises(UnsupportedLayoutError, match=match):
            read_cloupe("fake.cloupe", include_image=False, verbose=False)


def test_read_cloupe_layout_check_false_reads_unknown_55um_with_unset_array_positions(monkeypatch, tmp_path):
    _patch_barcodes(monkeypatch, tmp_path, _UNKNOWN_SPOTS)
    d = read_cloupe("fake.cloupe", include_image=False, layout_check=False, verbose=False)
    assert d.format_info["layout"] == "visium_spots" and "spot_slide" not in d.format_info
    assert d.array_row.tolist() == [0, 0, 0] and d.array_col.tolist() == [0, 0, 0]
    assert d.counts.shape == (3, 3)


def test_read_cloupe_reads_55um_v1_spots_with_grid_from_the_slide_table(monkeypatch, tmp_path):
    _patch_barcodes(monkeypatch, tmp_path, _V1_SPOTS)
    d = read_cloupe("fake.cloupe", include_image=False, verbose=False)      # default checks
    assert d.format_info["spot_slide"]["type"] == "v1"
    # Grid positions of these barcodes on every Visium v1 slide (public
    # V1_Adult_Mouse_Brain and Visium_FFPE_Mouse_Brain_IF tissue_positions).
    assert d.array_row.tolist() == [50, 59, 14] and d.array_col.tolist() == [102, 19, 94]
    assert d.scalefactors["bin_size_um"] is None                           # spots are not bins


def test_spot_grid_tables_are_complete_hexagonal_grids():
    from cloupe_extract.extract import spot_grids
    g = spot_grids()
    # slide type: (spots, rows, columns) -- 6.5 mm slides 78 x 128 grid
    # positions, 11 mm (V5) 128 x 224; half the positions hold a spot (hexagonal)
    expected = {"v1": (4992, 78, 128), "v4": (4992, 78, 128), "v5": (14336, 128, 224)}
    assert set(g) == set(expected)
    for slide, t in g.items():
        n, nr, nc = expected[slide]
        pos = list(t["grid"].values())
        assert len(t["grid"]) == n == len(set(pos)) == nr * nc // 2          # no duplicates
        assert {r for r, _ in pos} == set(range(nr)) and {c for _, c in pos} == set(range(nc))
        assert all((r + c) % 2 == 0 for r, c in pos)                         # hexagonal: alternate columns per row
        assert t["meta"]["n_spots"] == n and t["meta"]["held_out_for_validation"]
    slides = list(g)
    for i, a in enumerate(slides):                                           # slide types share no barcode
        for b in slides[i + 1:]:
            assert not set(g[a]["grid"]) & set(g[b]["grid"]), (a, b)


def test_identify_spot_slide_needs_every_barcode_on_one_slide_type():
    from cloupe_extract.extract import identify_spot_slide, spot_grids
    v4 = list(spot_grids()["v4"]["grid"])[:3]
    assert identify_spot_slide(_V1_SPOTS) == "v1"
    assert identify_spot_slide([b + "-1" for b in v4]) == "v4"
    assert identify_spot_slide(_V1_SPOTS + [v4[0] + "-1"]) is None          # mixed: never by majority
    assert identify_spot_slide(_UNKNOWN_SPOTS) is None
    assert identify_spot_slide([]) is None


# ---------------------------------------------------------------------------
# 16-bit fluorescence tiles (e.g. Visium_HD_Human_Breast_Cancer_FFPE, Space
# Ranger 3.1.2): kept at full depth, never clipped at 255 by an RGB
# conversion; displayed scaled 0 -> channel max, as Space Ranger does.
# ---------------------------------------------------------------------------

def _gray16(values):
    return Image.fromarray(np.asarray(values, dtype=np.uint16))


def test_stitch_tiles_keeps_16bit_tiles_at_full_depth():
    a = np.array([[0, 1000], [30000, 65535]], dtype=np.uint16)
    cl = _FakeCloupeTiles(dims=(2, 2), tile_size=2, tiles={5: {(0, 0): _gray16(a)}})
    img = stitch_tiles(cl)
    assert img.mode == "F"
    assert np.asarray(img).tolist() == a.astype(float).tolist()


def test_stitch_image_single_16bit_channel_scales_to_its_max():
    a = np.array([[0, 10000], [20000, 40000]], dtype=np.uint16)
    cl = _FakeCloupeTiles(dims=(2, 2), tile_size=2, tiles={5: {(0, 0): _gray16(a)}})
    rgb = np.asarray(stitch_image(cl))
    assert rgb.shape == (2, 2, 3)
    assert rgb[..., 0].tolist() == [[0, 63], [127, 255]]


def test_stitch_image_16bit_multichannel_composite_scales_each_channel():
    def fake():
        blocks, offset = {}, [0]
        def put(data):
            start = offset[0]; offset[0] += len(data) + 1
            blocks[(start, start + len(data))] = data
            return {"Start": start, "End": start + len(data)}
        ts, ims, sts = [], [], []
        for i, (vals, color) in enumerate([([[0, 20000]], "#00ff00"), ([[5000, 10000]], "#ff0000")]):
            buf = io.BytesIO(); _gray16(vals).save(buf, format="PNG")
            ts.append({"ParentUuid": f"u{i}", "Dims": [2, 1], "TileSize": 2, "TileOverlap": 0,
                       "Tiles": {"1/0_0.png": put(buf.getvalue())}})
            ims.append({"Uuid": f"u{i}", "Channel": i, "Type": "fluorescent"})
            sts.append({"ParentUuid": f"u{i}", "Contents": put(json.dumps({"colorize": color, "name": f"C{i}"}).encode())})
        return _FakeCloupeBlocks(index_block={"SpatialImageTiles": ts, "SpatialImages": ims,
                                              "SpatialImageSettings": sts}, blocks=blocks)
    rgb = np.asarray(stitch_image(fake()))
    # green channel: 0, 20000/20000 -> 0, 255; red channel: 5000/10000, 10000/10000 -> 127, 255
    assert rgb[0, 0].tolist() == [127, 0, 0] and rgb[0, 1].tolist() == [255, 255, 0]


def test_tile_reader_returns_16bit_tiles_unclipped(tmp_path):
    from cloupe_extract import TileReader
    a = np.array([[0, 300], [40000, 65535]], dtype=np.uint16)
    path, tile_set = _write_tile_file(tmp_path, {3: {(0, 0): _gray16(a)}}, (2, 2), 2, 0)
    tr = TileReader(path, tile_set)
    assert tr.dtype == np.uint16
    t = tr.read_tile(3, 0, 0)
    assert t.dtype == np.uint16 and t.tolist() == a.tolist()


# ---------------------------------------------------------------------------
# Feature types from the matrix's own FeatureTypeOffsets table; its "...Sum"
# categories are the synthetic rows (incl. normalized_sum_* in antibody files).
# ---------------------------------------------------------------------------

def test_read_feature_types_from_offsets_table():
    table = json.dumps({"labels": ["Gene Expression", "Antibody Capture", "Sum", "Normalized Sum"],
                        "offsets": [0, 3, 5, 6], "indices": None}).encode()
    cl = _FakeCloupeBlocks(index_block={"Matrices": [{"FeatureCount": 7,
                                                      "FeatureTypeOffsets": {"Start": 0, "End": len(table)}}]},
                           blocks={(0, len(table)): table})
    assert read_feature_types(cl) == ["Gene Expression"] * 3 + ["Antibody Capture"] * 2 + ["Sum", "Normalized Sum"]


def test_exclude_synthetic_totals_drops_normalized_sum_and_listed_ids():
    ids = ["G1", "P1", "type_sum_Gene Expression", "normalized_sum_TRUE", "weird_total"]
    csr = scipy.sparse.csr_matrix(np.arange(10).reshape(5, 2))
    kept_ids, _, kept, excluded = exclude_synthetic_totals(ids, ids, csr, synthetic_ids={"weird_total"})
    assert kept_ids == ["G1", "P1"] and kept.shape == (2, 2)
    assert excluded == ["type_sum_Gene Expression", "normalized_sum_TRUE", "weird_total"]


def test_get_embeddings_keeps_duplicate_projection_names():
    cl = _FakeCloupeBlocks(projections=[
        {"name": "antibody_capture_2-d", "ndim": 2, "coordinates": [[1.0], [2.0]]},
        {"name": "antibody_capture_2-d", "ndim": 2, "coordinates": [[3.0], [4.0]]},
    ])
    emb = get_embeddings(cl)
    assert list(emb) == ["antibody_capture_2-d", "antibody_capture_2-d_2"]
    assert emb["antibody_capture_2-d_2"].tolist() == [[3.0, 4.0]]


# ---------------------------------------------------------------------------
# _matrix.read_counts_csc(): the count matrix streamed from its compressed
# CSR blocks straight into int32 CSC, two passes, bounded memory.
# ---------------------------------------------------------------------------

from cloupe_extract._matrix import read_counts_csc


def _matrix_info(tmp_path, dense, name="m.bin", member_elems=None):
    info = _write_csr_blocks(tmp_path / name, dense, member_elems=member_elems)
    info.update(FeatureCount=dense.shape[0], BarcodeCount=dense.shape[1])
    return str(tmp_path / name), info


def test_read_counts_csc_matches_scipy_across_many_small_chunks(tmp_path):
    rng = np.random.default_rng(3)
    dense = rng.integers(1, 50, size=(40, 300)) * (rng.random((40, 300)) < 0.15)
    dense[7] = 0                       # an empty row
    path, info = _matrix_info(tmp_path, dense.astype(float))
    keep = np.ones(40, dtype=bool)
    keep[[3, 38, 39]] = False          # a middle row and a trailing suffix
    for chunk in (1, 7, 64, 10_000):   # rows split across chunks, and one chunk
        m, n_zero = read_counts_csc(path, info, keep_rows=keep, chunk=chunk)
        assert m.format == "csc" and m.dtype == np.int32 and m.indices.dtype == np.int32
        assert n_zero == 0 and m.has_sorted_indices
        assert np.array_equal(m.toarray(), dense[keep])
        # indices really are sorted within every column
        assert all(np.all(np.diff(m.indices[a:b]) > 0) for a, b in zip(m.indptr[:-1], m.indptr[1:]))


def test_read_counts_csc_drops_explicit_zeros(tmp_path):
    import gzip
    # Hand-built CSR with an explicit zero stored at (0, 1)
    data, indices, indptr = np.array([5.0, 0.0, 2.0]), np.array([0, 1, 2]), np.array([0, 2, 3])
    buf, info = bytearray(), {"FeatureCount": 2, "BarcodeCount": 3}
    for key, arr in (("CSRValues", data.astype("<f8")), ("CSRIndices", indices.astype("<u8")),
                     ("CSRPointers", indptr.astype("<u8"))):
        payload = gzip.compress(arr.tobytes())
        info[key] = {"Start": len(buf), "End": len(buf) + len(payload), "ArraySize": arr.size}
        buf += payload
    (tmp_path / "z.bin").write_bytes(bytes(buf))
    m, n_zero = read_counts_csc(str(tmp_path / "z.bin"), info)
    assert n_zero == 1 and m.nnz == 2
    assert m.toarray().tolist() == [[5, 0, 0], [0, 0, 2]]


@pytest.mark.parametrize("bad", [1.5, -1.0, float("nan"), 2.0**31])
def test_read_counts_csc_refuses_values_that_are_not_counts(tmp_path, bad):
    dense = np.array([[1.0, 0, 2], [0, bad, 0]])
    path, info = _matrix_info(tmp_path, dense)
    with pytest.raises(ValueError, match="non-negative integers"):
        read_counts_csc(path, info)


def test_read_counts_csc_rejects_inconsistent_blocks(tmp_path):
    dense = np.array([[1.0, 0, 2], [0, 3, 0]])
    path, info = _matrix_info(tmp_path, dense)
    with pytest.raises(ValueError, match="barcode index out of range"):
        read_counts_csc(path, dict(info, BarcodeCount=2))
    with pytest.raises(ValueError, match="row-pointer"):
        read_counts_csc(path, dict(info, FeatureCount=3))
    short = dict(info, CSRValues=dict(info["CSRValues"], ArraySize=2))
    with pytest.raises(ValueError, match="differ in length"):
        read_counts_csc(path, short)


def test_read_counts_csc_empty_matrix(tmp_path):
    path, info = _matrix_info(tmp_path, np.zeros((2, 4)))
    m, n_zero = read_counts_csc(path, info)
    assert m.shape == (2, 4) and m.nnz == 0 and n_zero == 0


def _random_counts(seed=3, shape=(40, 300)):
    rng = np.random.default_rng(seed)
    return (rng.integers(1, 50, size=shape) * (rng.random(shape) < 0.15)).astype(float)


def test_read_counts_csc_indexed_bgzf_blocks_decode_in_parallel(tmp_path):
    from cloupe_extract._matrix import _member_index
    dense = _random_counts()
    path, info = _matrix_info(tmp_path, dense, member_elems=37)
    nnz = info["CSRValues"]["ArraySize"]
    assert _member_index(path, info["CSRValues"], nnz * 8) is not None  # index is used
    keep = np.ones(40, dtype=bool)
    keep[[0, 39]] = False
    for chunk in (1, 50, 10_000):  # chunks shorter than, longer than, and the whole block
        m, _ = read_counts_csc(path, info, keep_rows=keep, chunk=chunk)
        assert np.array_equal(m.toarray(), dense[keep])


def test_read_counts_csc_ignores_an_index_that_does_not_fit(tmp_path):
    from cloupe_extract._matrix import _member_index
    dense = _random_counts(seed=4)
    path, info = _matrix_info(tmp_path, dense, member_elems=37)
    bad = dict(info["CSRValues"]["Index"], ArraySize=info["CSRValues"]["Index"]["ArraySize"] - 2)
    info["CSRValues"] = dict(info["CSRValues"], Index=bad)
    assert _member_index(path, info["CSRValues"], info["CSRValues"]["ArraySize"] * 8) is None
    m, _ = read_counts_csc(path, info)  # decoded sequentially instead
    assert np.array_equal(m.toarray(), dense)


def test_read_counts_csc_refuses_a_corrupt_indexed_member(tmp_path):
    dense = _random_counts(seed=5)
    path, info = _matrix_info(tmp_path, dense, member_elems=37)
    raw = bytearray((tmp_path / "m.bin").read_bytes())
    raw[info["CSRIndices"]["Start"] + 30] ^= 0xFF  # inside the first member's deflate data
    (tmp_path / "m.bin").write_bytes(bytes(raw))
    with pytest.raises(ValueError):
        read_counts_csc(path, info)


# ---------------------------------------------------------------------------
# Cell-segmentation GeoJSON: fast regex + np.fromstring path vs json.loads
# ---------------------------------------------------------------------------

from cloupe_extract.extract import _geojson_rings_fast, _geojson_rings_json


def _sr_geojson(features):
    """Space Ranger's compact GeoJSON text for (cell_id, rings) pairs."""
    feats = [{"type": "Feature", "id": 0, "geometry": {"type": "Polygon", "coordinates": rings},
              "properties": {"objectType": "", "cell_id": cid}} for cid, rings in features]
    return json.dumps({"type": "FeatureCollection", "features": feats},
                      separators=(",", ":")).encode()


_SR_FEATURES = [
    (2, [[[3643.3, 13932.7], [3643.3, 13940], [3650.6, 13939.9], [3643.3, 13932.7]]]),
    (12, [[[-1.5e-3, 2.25], [1e5, 0.1], [7, 8.000001], [-1.5e-3, 2.25]]]),
    (7, [[[0, 0], [1, 0], [1, 1], [0, 0]]]),
    (12, [[[10, 10], [11, 10], [11, 11], [10, 10]]]),   # duplicate id: later wins
]


def test_geojson_fast_path_matches_json_loads_exactly():
    raw = _sr_geojson(_SR_FEATURES)
    fast = _geojson_rings_fast(raw)
    assert fast is not None
    slow = _geojson_rings_json(raw)
    for a, b in zip(fast, slow):
        assert a.dtype == b.dtype and np.array_equal(a, b)
    assert fast[0].tolist() == [2, 12, 7, 12] and fast[1].tolist() == [0, 4, 8, 12, 16]


@pytest.mark.parametrize("features", [
    [(1, [[[0, 0], [4, 0], [4, 4], [0, 0]], [[1, 1], [2, 1], [2, 2], [1, 1]]])],   # a hole
    [(1, [[[0, 0, 5], [4, 0, 5], [4, 4, 5], [0, 0, 5]]])],                          # 3-D vertices
])
def test_geojson_fast_path_declines_anything_irregular(features):
    raw = _sr_geojson(features)
    assert _geojson_rings_fast(raw) is None
    assert _geojson_rings_json(raw)[1].tolist() == [0, 4]  # the exterior ring, x/y only


def test_geojson_fast_path_declines_multipolygons():
    raw = _sr_geojson(_SR_FEATURES).replace(b'"Polygon"', b'"MultiPolygon"', 1)
    assert _geojson_rings_fast(raw) is None


def test_cellseg_positions_same_through_both_paths():
    barcodes = ["cellid_000000002-1", "cellid_000000099-1", "cellid_000000012-1", "cellid_000000007-1"]
    fast_raw = _sr_geojson(_SR_FEATURES)
    slow_raw = json.dumps(json.loads(fast_raw)).encode()  # spaced: fast path declines it
    assert _geojson_rings_fast(slow_raw) is None
    out = []
    for raw in (fast_raw, slow_raw):
        class _Fake:
            def read_block(self, start, end, as_json=False, verbose=False, _raw=raw):
                return _raw
        out.append(extract_module._cellseg_positions_from_geojson(
            _Fake(), {"Start": 0, "End": len(raw)}, barcodes, len(barcodes)))
    (c1, r1, f1, b1), (c2, r2, f2, b2) = out
    assert f1.tolist() == [True, False, True, True] and np.array_equal(f1, f2)
    assert np.array_equal(c1, c2, equal_nan=True) and np.array_equal(r1, r2, equal_nan=True)
    assert b1.barcode_index.tolist() == [0, 2, 3]
    for name in ("barcode_index", "offsets", "x", "y"):
        assert np.array_equal(getattr(b1, name), getattr(b2, name))
    # cell 12 appears twice: the later ring (the 10..11 square) wins
    k = b1.barcode_index.tolist().index(2)
    assert b1.x[b1.offsets[k]:b1.offsets[k + 1]].tolist() == [10, 11, 11, 10]


def test_bin_size_um_is_exact_for_visium_hd_barcodes():
    from cloupe_extract.extract import _bin_size_um
    # mpp * bin_px is 7.999999999999999 on the public CRC file; the barcode
    # states the nominal size exactly, as Space Ranger's scalefactors do.
    assert _bin_size_um(["s_008um_00269_00526-1"], 0.2737012522439323, 29.22894920798577) == 8.0
    assert _bin_size_um(["s_002um_00001_00002-1"], 0.27, 7.4) == 2.0
    assert _bin_size_um(["cellid_000000002-1"], 0.5, 4.0) == 2.0
    assert _bin_size_um(["cellid_000000002-1"], None, 4.0) is None
    assert _bin_size_um([], 0.5, 4.0) == 2.0


def _exact_level(native, d):
    """A pyramid level with exact Deep Zoom geometry: level pixel i is the
    mean of native pixels [i*d, (i+1)*d) (edge-replicated past the image),
    so the level is ceil(native/d) px with a partial last pixel."""
    a = np.asarray(native)
    h, w = a.shape[:2]
    H, W = -(-h // d) * d, -(-w // d) * d
    a = np.pad(a, ((0, H - h), (0, W - w), (0, 0)), mode="edge")
    return Image.fromarray(a).reduce(d)


def _blob_centroid(img):
    g = np.asarray(img.convert("L"), dtype=float)
    ys, xs = np.mgrid[:g.shape[0], :g.shape[1]]
    return (xs * g).sum() / g.sum(), (ys * g).sum() / g.sum()


def test_stitch_tiles_downsample_keeps_exact_geometry_at_the_far_edge():
    # 1003 x 803 px: not a multiple of the level factor 8, so the level's
    # last pixel covers only part of 8 native px. Resizing the whole level
    # canvas to the target (up to 0.6.x) stretched that fraction across the
    # image and put a blob near the far edge ~0.6 output px off.
    w, h, d = 1003, 803, 8
    ys, xs = np.mgrid[:h, :w]
    cx, cy = 951.0, 760.0
    g = np.exp(-((xs - cx) ** 2 + (ys - cy) ** 2) / (2 * 12.0 ** 2))
    native = Image.fromarray((np.stack([g] * 3, axis=-1) * 255).astype(np.uint8))
    level = _exact_level(native, d)
    tiles = {10: _dzi_tiles(native, 128, 1), 7: _dzi_tiles(level, 128, 1)}
    cl = _FakeCloupeTiles(dims=(w, h), tile_size=128, tiles=tiles, tile_overlap=1)
    target = (round(w / d), round(h / d))           # (125, 100): sourced from level 7
    img = stitch_tiles(cl, target_size=target)
    assert img.size == target
    ex, ey = _blob_centroid(img)
    sx, sy = target[0] / w, target[1] / h
    # pixel-centre convention: native x maps to (x + 0.5) * s - 0.5
    assert abs(ex - ((cx + 0.5) * sx - 0.5)) < 0.1
    assert abs(ey - ((cy + 0.5) * sy - 0.5)) < 0.1


def test_stitch_tiles_downsampled_region_is_not_shifted_by_level_rounding():
    # A region whose edges fall inside level pixels must come out where
    # those native pixels are, not snapped outward to the level grid.
    w, h, d = 1003, 803, 8
    ys, xs = np.mgrid[:h, :w]
    cx, cy = 437.0, 389.0
    g = np.exp(-((xs - cx) ** 2 + (ys - cy) ** 2) / (2 * 10.0 ** 2))
    native = Image.fromarray((np.stack([g] * 3, axis=-1) * 255).astype(np.uint8))
    tiles = {10: _dzi_tiles(native, 128, 1), 7: _dzi_tiles(_exact_level(native, d), 128, 1)}
    cl = _FakeCloupeTiles(dims=(w, h), tile_size=128, tiles=tiles, tile_overlap=1)
    region = (301, 253, 581, 525)                    # 280 x 272 px, edges off the 8-px grid
    target = (35, 34)
    img = stitch_tiles(cl, region=region, target_size=target)
    ex, ey = _blob_centroid(img)
    sx, sy = target[0] / (region[2] - region[0]), target[1] / (region[3] - region[1])
    assert abs(ex - ((cx - region[0] + 0.5) * sx - 0.5)) < 0.1
    assert abs(ey - ((cy - region[1] + 0.5) * sy - 0.5)) < 0.1
