# Opt-in: regression guard for the cell-segmentation diagonal-collapse bug
# (Centers read as interleaved (x,y) pairs instead of struct-of-arrays,
# producing pxl_row ~= pxl_col for 30-40% of cells in every real
# cell-segmented .cloupe file checked). There's no official ground-truth
# output to cross-validate cell-segmentation positions against the way HD
# binned data has (see test_integration_visium_hd.py), so this test asserts
# the same diagnostic used to find and confirm the fix: real 2D tissue
# positions should not show a near-perfect x~=y correlation.
#
# Not run by default (no real .cloupe file is committed to this repo) --
# set LOUPE2PY_CELLSEG_TEST_FILE to a real cell-segmentation .cloupe file to
# run it, e.g.:
#   LOUPE2PY_CELLSEG_TEST_FILE="/path/to/sample_cell.cloupe" pytest tests/test_integration_cellseg.py

import os

import numpy as np
import pandas as pd
import pytest

test_file = os.environ.get("LOUPE2PY_CELLSEG_TEST_FILE", "")
needs_test_file = pytest.mark.skipif(
    not test_file, reason="Set LOUPE2PY_CELLSEG_TEST_FILE to run the cell-segmentation regression test"
)


@needs_test_file
def test_cellseg_positions_are_not_scrambled_onto_a_diagonal(tmp_path):
    from loupe2py import extract_cloupe

    if not os.path.exists(test_file):
        pytest.skip(f"{test_file} not found")

    extract_cloupe(test_file, str(tmp_path), include_image=False)
    pos = pd.read_csv(tmp_path / "tissue_positions.csv")

    row = pos["pxl_row_in_fullres"].to_numpy()
    col = pos["pxl_col_in_fullres"].to_numpy()

    corr = np.corrcoef(row, col)[0, 1]
    coeffs = np.polyfit(col, row, 1)
    resid = np.abs(row - np.polyval(coeffs, col))
    diag_frac = (resid < 5).mean()

    print(f"n={len(pos)}  corr(pxl_row, pxl_col)={corr:.4f}  near-diagonal fraction={diag_frac:.4f}")

    # Real 2D tissue positions should not correlate this strongly; a bug
    # that scrambles Centers onto (roughly) the diagonal produces |corr| well
    # above 0.9 and a near-diagonal fraction in the 30-40% range (see the
    # bug report this test guards against). Healthy real data observed so
    # far tops out well under these thresholds.
    assert abs(corr) < 0.5
    assert diag_frac < 0.05

    # array_row/array_col are unconditionally 0 for cell-segmentation data
    # by design (no fixed grid exists) -- confirm that's still true rather
    # than silently changing, since downstream code/docs assume it.
    assert (pos["array_row"] == 0).all()
    assert (pos["array_col"] == 0).all()


# ---------------------------------------------------------------------------
# Exact agreement with Space Ranger on the public 10x Visium HD Human Kidney
# FFPE cell-segmentation sample (Space Ranger 4.0.1). Get the data with
# paper/00_download.sh table1, then:
#   LOUPE2PY_CELLSEG_TEST_DIR=<data>/kidney_cellseg pytest tests/test_integration_cellseg.py
# The directory holds cloupe_cell.cloupe and segmented_outputs/ (or
# official/segmented_outputs/) with filtered_feature_cell_matrix.h5 and
# cell_segmentations.geojson.
# ---------------------------------------------------------------------------

import hashlib
import json

cell_dir = os.environ.get("LOUPE2PY_CELLSEG_TEST_DIR", "")
needs_cell_dir = pytest.mark.skipif(
    not cell_dir, reason="Set LOUPE2PY_CELLSEG_TEST_DIR to run the Kidney cell-segmentation test")
KIDNEY_FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "kidney_cell_expected.json")


def _seg_dir():
    for d in (os.path.join(cell_dir, "segmented_outputs"),
              os.path.join(cell_dir, "official", "segmented_outputs")):
        if os.path.exists(os.path.join(d, "filtered_feature_cell_matrix.h5")):
            return d
    pytest.skip(f"no segmented_outputs/filtered_feature_cell_matrix.h5 under {cell_dir}")


@pytest.fixture(scope="module")
def kidney():
    from loupe2py import cloupe_to_anndata
    path = os.path.join(cell_dir, "cloupe_cell.cloupe")
    if not os.path.exists(path):
        pytest.skip(f"cloupe_cell.cloupe not found in {cell_dir}")
    return cloupe_to_anndata(path, include_image=False)


@pytest.fixture(scope="module")
def official_rings():
    with open(os.path.join(_seg_dir(), "cell_segmentations.geojson")) as f:
        gj = json.load(f)
    return {"cellid_%09d-1" % int(ft["properties"]["cell_id"]):
            np.asarray(ft["geometry"]["coordinates"][0], dtype=float) for ft in gj["features"]}


@needs_cell_dir
def test_kidney_counts_match_fixture_and_official_matrix(kidney):
    import h5py
    import scipy.sparse
    with open(KIDNEY_FIXTURE) as f:
        fx = json.load(f)
    assert kidney.n_obs == fx["n_barcodes"] and kidney.n_vars == fx["n_features"]
    assert kidney.X.nnz == fx["nnz"]
    assert int(kidney.obs["total_counts"].sum()) == fx["total_counts"]
    assert hashlib.sha256("\n".join(sorted(kidney.obs_names)).encode()).hexdigest() == fx["barcode_set_sha256"]
    with h5py.File(os.path.join(_seg_dir(), "filtered_feature_cell_matrix.h5"), "r") as f:
        g = f["matrix"]
        M = scipy.sparse.csc_matrix((g["data"][:].astype(np.int64), g["indices"][:], g["indptr"][:]),
                                    shape=tuple(g["shape"][:]))
        obc = [b.decode() for b in g["barcodes"][:]]
    oi = pd.Index(obc).get_indexer(kidney.obs_names)
    assert (oi >= 0).all()
    B = M[:, oi].T.tocsr()
    assert (kidney.X.astype(np.int64).tocsr() != B).nnz == 0


@needs_cell_dir
def test_kidney_centroids_match_official_polygons(kidney, official_rings):
    import shapely
    bcs = list(kidney.obs_names)
    assert all(b in official_rings for b in bcs)
    lens = np.array([len(official_rings[b]) for b in bcs])
    polys = shapely.from_ragged_array(
        shapely.GeometryType.POLYGON, np.concatenate([official_rings[b] for b in bcs]),
        (np.concatenate([[0], np.cumsum(lens)]), np.arange(len(bcs) + 1)))
    c = shapely.centroid(polys)
    assert np.abs(kidney.obsm["spatial"][:, 0] - shapely.get_x(c)).max() < 1e-9
    assert np.abs(kidney.obsm["spatial"][:, 1] - shapely.get_y(c)).max() < 1e-9


@needs_cell_dir
def test_kidney_polygons_identical_to_official(official_rings):
    pytest.importorskip("spatialdata")
    import shapely
    from loupe2py import cloupe_to_spatialdata
    sd = cloupe_to_spatialdata(os.path.join(cell_dir, "cloupe_cell.cloupe"), include_image=False)
    gdf = sd.shapes[next(k for k in sd.shapes if k.endswith("_cell_segmentations"))]
    for bc, geom in zip(gdf.index, gdf.geometry):
        assert np.array_equal(shapely.get_coordinates(geom.exterior), official_rings[bc]), bc
