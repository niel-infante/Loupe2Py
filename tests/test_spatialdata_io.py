# cloupe_to_spatialdata() and its pieces, on synthetic data: no real
# .cloupe file needed. Skipped unless the optional SpatialData dependencies
# (pip install "loupe2py[spatialdata]") are installed.

import io

import numpy as np
import pandas as pd
import pytest
import scipy.sparse
from PIL import Image

pytest.importorskip("spatialdata")
pytest.importorskip("geopandas")

from cloupe_extract import TileReader
from cloupe_extract.model import CellBoundaries, CloupeData, Labels
from loupe2py import spatialdata_io as sio


# ---------------------------------------------------------------------------
# Grid-to-image homography and bin outlines
# ---------------------------------------------------------------------------

H_TRUE = np.array([[29.2, 0.39, 40600.0], [0.39, -29.2, 22365.0], [1.5e-7, 5e-8, 1.0]])


def _grid(n=40):
    rr, cc = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    r, c = rr.ravel().astype(np.int32), cc.ravel().astype(np.int32)
    px, py = sio.apply_homography(H_TRUE, c.astype(float), r.astype(float))
    return r, c, py, px


def test_fit_grid_homography_recovers_a_projective_grid_exactly():
    r, c, py, px = _grid()
    H, resid = sio.fit_grid_homography(r, c, py, px)
    assert resid < 1e-6
    assert np.allclose(H, H_TRUE, rtol=1e-6, atol=1e-9)


def _binned_data(r, c, py, px, **kw):
    n = len(r)
    return CloupeData(
        counts=scipy.sparse.csc_matrix((2, n), dtype=np.int32),
        barcodes=[f"s_008um_{a:05d}_{b:05d}-1" for a, b in zip(r, c)],
        feature_ids=["G1", "G2"], feature_names=["G1", "G2"], feature_types=["Gene Expression"] * 2,
        pxl_row=np.asarray(py, float), pxl_col=np.asarray(px, float),
        array_row=np.asarray(r, np.int32), array_col=np.asarray(c, np.int32), has_spatial=True,
        scalefactors={"spot_diameter_fullres": 29.2, "bin_size_um": 8.0, "microns_per_pixel": 0.274,
                      "tissue_hires_scalef": 1.0, "tissue_lowres_scalef": 1.0},
        image=None, embeddings={}, in_secondary_analysis=np.ones(n, bool),
        clusterings={}, celltracks={}, format_info={"versions": {}, "warnings": [], "provenance": {}},
        **kw,
    )


def test_bin_square_shapes_tile_the_grid_exactly():
    r, c, py, px = _grid(10)
    d = _binned_data(r, c, py, px)
    shp = sio.bin_square_shapes(d, d.barcodes)
    assert list(shp.geometry.geom_type.unique()) == ["Polygon"]
    cen = np.column_stack([shp.geometry.centroid.x, shp.geometry.centroid.y])
    assert np.abs(cen - np.column_stack([px, py])).max() < 1e-3
    a = shp.loc[d.barcodes[0]].geometry          # (0, 0)
    b = shp.loc[d.barcodes[1]].geometry          # (0, 1): right neighbour
    assert a.intersection(b).area == pytest.approx(0, abs=1e-6)
    assert a.intersection(b).length == pytest.approx(np.hypot(29.2, 0.39), rel=2e-2)


def test_bin_square_shapes_fall_back_to_circles_without_a_grid():
    rng = np.random.default_rng(0)
    r, c = rng.integers(0, 50, 30).astype(np.int32), rng.integers(0, 50, 30).astype(np.int32)
    py, px = rng.uniform(0, 1000, 30), rng.uniform(0, 1000, 30)   # unrelated to the grid
    d = _binned_data(r, c, py, px)
    with pytest.warns(UserWarning, match="circles"):
        shp = sio.bin_square_shapes(d, d.barcodes)
    assert list(shp.geometry.geom_type.unique()) == ["Point"] and "radius" in shp


# ---------------------------------------------------------------------------
# Cell polygons
# ---------------------------------------------------------------------------

def _cell_boundaries():
    # Two cells: a square for barcode 1, a triangle for barcode 0 (stored in
    # barcode order, closed rings, like real GeoJSON).
    x = np.array([0, 4, 2, 0, 10, 12, 12, 10, 10], float)
    y = np.array([0, 0, 3, 0, 10, 10, 12, 12, 10], float)
    return CellBoundaries(barcode_index=np.array([0, 1], np.int32),
                          offsets=np.array([0, 4, 9], np.int64), x=x, y=y)


def test_cell_boundary_shapes_are_the_exact_polygons_indexed_by_barcode():
    shp = sio.cell_boundary_shapes(_cell_boundaries(), ["cellid_1-1", "cellid_2-1"])
    assert list(shp.index) == ["cellid_1-1", "cellid_2-1"]
    assert shp.loc["cellid_2-1"].geometry.area == 4.0
    assert list(shp.loc["cellid_1-1"].geometry.exterior.coords) == [(0, 0), (4, 0), (2, 3), (0, 0)]


# ---------------------------------------------------------------------------
# Lazy multiscale image over a Deep Zoom tile file
# ---------------------------------------------------------------------------

def _tile_file(tmp_path, native, tile_size=32, overlap=1, n_levels=3, max_level=8):
    w, h = native.size
    index, offset, path = {}, 0, tmp_path / "tiles.bin"
    with open(path, "wb") as f:
        for k in range(n_levels):
            d = 2 ** k
            img = native if k == 0 else native.resize((-(-w // d), -(-h // d)), Image.BOX)
            lw, lh = img.size
            for row in range(-(-lh // tile_size)):
                for col in range(-(-lw // tile_size)):
                    box = (max(0, col * tile_size - overlap), max(0, row * tile_size - overlap),
                           min(lw, (col + 1) * tile_size + overlap), min(lh, (row + 1) * tile_size + overlap))
                    buf = io.BytesIO(); img.crop(box).save(buf, format="PNG"); data = buf.getvalue()
                    f.write(data)
                    index[f"{max_level - k}/{col}_{row}.png"] = {"Start": offset, "End": offset + len(data)}
                    offset += len(data)
    return TileReader(str(path), {"Dims": [w, h], "TileSize": tile_size, "TileOverlap": overlap,
                                  "Tiles": index})


def _noise(w, h, seed=0):
    return Image.fromarray(np.random.default_rng(seed).integers(0, 256, (h, w, 3), dtype=np.uint8))


def test_lazy_multiscale_image_scale0_is_the_native_image(tmp_path):
    native = _noise(150, 95)
    tree = sio.lazy_multiscale_image(_tile_file(tmp_path, native))
    assert list(tree.keys()) == ["scale0", "scale1", "scale2"]
    s0 = tree["scale0"]["image"]
    assert s0.data.chunksize == (3, 32, 32)                      # one chunk per tile
    assert np.array_equal(s0.values.transpose(1, 2, 0), np.asarray(native))
    assert tree["scale1"]["image"].shape == (3, 48, 75)          # ceil halving, Deep Zoom
    assert s0.coords["x"].values[0] == 0.5                       # spatialdata pixel centres


def test_lazy_multiscale_image_supports_spatial_queries(tmp_path):
    from spatialdata import SpatialData, bounding_box_query
    native = _noise(150, 95, seed=1)
    sdata = SpatialData(images={"img": sio.lazy_multiscale_image(_tile_file(tmp_path, native))})
    crop = bounding_box_query(sdata, axes=("x", "y"), min_coordinate=[40, 20], max_coordinate=[100, 70],
                              target_coordinate_system="global")
    got = crop.images["img"]["scale0"]["image"].values.transpose(1, 2, 0)
    assert np.array_equal(got, np.asarray(native)[20:70, 40:100])


# ---------------------------------------------------------------------------
# cloupe_to_spatialdata() assembly (read_cloupe / tile reading stubbed)
# ---------------------------------------------------------------------------

def test_cloupe_to_spatialdata_assembles_cells_table_and_image(tmp_path, monkeypatch):
    fake = tmp_path / "sample.cloupe"
    fake.write_bytes(b"")
    data = CloupeData(
        counts=scipy.sparse.csc_matrix(np.array([[1, 0], [0, 2]], dtype=np.int32)),
        barcodes=["cellid_1-1", "cellid_2-1"],
        feature_ids=["G1", "G2"], feature_names=["G1", "MT-X"], feature_types=["Gene Expression"] * 2,
        pxl_row=np.array([1.0, 11.0]), pxl_col=np.array([2.0, 11.0]),
        array_row=np.zeros(2, np.int32), array_col=np.zeros(2, np.int32), has_spatial=True,
        scalefactors={"spot_diameter_fullres": 36.5, "microns_per_pixel": 0.274,
                      "tissue_hires_scalef": 1.0, "tissue_lowres_scalef": 1.0, "bin_size_um": None},
        image=None, embeddings={}, in_secondary_analysis=np.ones(2, bool),
        clusterings={"Gene Expression K-means (K=2)": Labels(np.array([0, 1], np.int32), ["Cluster 1", "Cluster 2"])},
        celltracks={"Pathologist, v2": Labels(np.array([0, -1], np.int32), ["Tumor, invasive"])},
        format_info={"versions": {}, "warnings": [], "provenance": {}},
        cell_boundaries=_cell_boundaries(),
    )
    reader = _tile_file(tmp_path, _noise(40, 30, seed=2), n_levels=1)
    monkeypatch.setattr(sio, "read_cloupe", lambda *a, **k: data)
    monkeypatch.setattr(sio, "Cloupe", lambda *a, **k: None)
    monkeypatch.setattr(sio.TileReader, "from_cloupe", classmethod(lambda cls, *a, **k: reader))
    monkeypatch.setattr(sio, "image_channels", lambda cl: [])   # brightfield

    sd = sio.cloupe_to_spatialdata(str(fake))
    assert set(sd.shapes) == {"sample_cell_segmentations"}
    assert set(sd.images) == {"sample_full_image"}
    t = sd.tables["cell_segmentations"]
    assert t.uns["spatialdata_attrs"] == {"region": "sample_cell_segmentations",
                                          "region_key": "region", "instance_key": "cell_id"}
    assert set(t.obs["cell_id"]) == set(sd.shapes["sample_cell_segmentations"].index)
    # Names sanitized for SpatialData, originals kept; labels exact
    renamed = t.uns["cloupe_column_names"]
    assert renamed["Pathologist__v2"] == "Pathologist, v2"
    assert t.obs["Pathologist__v2"].iloc[0] == "Tumor, invasive"
    assert "sr_Gene_Expression_K-means__K_2_" in t.obs



def test_multichannel_fluorescence_image_has_one_channel_per_stain(tmp_path):
    # Two fluorescence channels, each stored as grayscale-in-RGB tiles of
    # its own tile set (as real .cloupe IF files do).
    def gray_native(v):
        return Image.fromarray(np.full((30, 40, 3), v, dtype=np.uint8))
    (tmp_path / "a").mkdir(); (tmp_path / "b").mkdir()
    r1 = _tile_file(tmp_path / "a", gray_native(40), n_levels=1)
    r2 = _tile_file(tmp_path / "b", gray_native(200), n_levels=1)
    tree = sio.lazy_multiscale_image(r1, channel_readers=[r1, r2], channel_names=["DAPI", "DAPI"])
    img = tree["scale0"]["image"]
    assert list(img.coords["c"].values) == ["DAPI", "DAPI_2"]       # names kept unique
    v = img.values
    assert v.shape == (2, 30, 40) and (v[0] == 40).all() and (v[1] == 200).all()


def test_55um_spots_are_circles_of_the_spot_diameter():
    # Standard Visium spots are round, on a hexagonal grid: circles, as
    # spatialdata-io's visium() reader makes them -- not the square bin outlines.
    import types
    from loupe2py.spatialdata_io import spot_circle_shapes
    d = types.SimpleNamespace(pxl_col=np.array([100.0, 200.0]), pxl_row=np.array([50.0, 60.0]),
                              scalefactors={"spot_diameter_fullres": 89.44})
    gdf = spot_circle_shapes(d, ["AAACAAGTATCTCCCA-1", "AAACACCAATAACTGC-1"])
    assert list(gdf.index) == ["AAACAAGTATCTCCCA-1", "AAACACCAATAACTGC-1"]
    assert (gdf.geometry.geom_type == "Point").all()
    assert gdf.geometry.x.tolist() == [100.0, 200.0] and gdf.geometry.y.tolist() == [50.0, 60.0]
    assert np.allclose(gdf["radius"], 89.44 / 2)
