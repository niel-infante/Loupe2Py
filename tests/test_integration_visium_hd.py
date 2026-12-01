# Opt-in: cloupe_to_anndata() against the official Space Ranger output for
# the public 10x Visium HD Human Colorectal Cancer sample (8 um bins, Space
# Ranger 4.0.1). Not run by default (the .cloupe is 7.7 GB). Get the data with
# paper/00_download.sh table1, then:
#   LOUPE2PY_TEST_DIR=<data>/crc_dataset pytest tests/test_integration_visium_hd.py
# <data>/crc_dataset holds cloupe_008um.cloupe and binned_outputs/square_008um/.
#
# Every comparison is exact: the .cloupe holds the same counts, positions and
# analysis Space Ranger wrote, so anything short of equality is a bug.

import hashlib
import json
import os

import numpy as np
import pandas as pd
import pytest

test_dir = os.environ.get("LOUPE2PY_TEST_DIR", "")
pytestmark = pytest.mark.skipif(
    not test_dir, reason="Set LOUPE2PY_TEST_DIR to run the Visium HD integration test")

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "crc_008um_expected.json")


def _digest(items):
    return hashlib.sha256("\n".join(items).encode("utf-8")).hexdigest()


@pytest.fixture(scope="module")
def fx():
    with open(FIXTURE) as f:
        return json.load(f)


@pytest.fixture(scope="module")
def official_dir():
    path = os.path.join(test_dir, "binned_outputs", "square_008um")
    if not os.path.isdir(path):
        pytest.skip(f"binned_outputs/square_008um not found in {test_dir}")
    return path


@pytest.fixture(scope="module")
def adata():
    from loupe2py import cloupe_to_anndata
    path = os.path.join(test_dir, "cloupe_008um.cloupe")
    if not os.path.exists(path):
        pytest.skip(f"cloupe_008um.cloupe not found in {test_dir}")
    return cloupe_to_anndata(path, include_image=False)


def test_matches_the_public_fixture(adata, fx):
    assert adata.n_obs == fx["n_barcodes"]
    assert adata.n_vars == fx["n_features"]
    assert adata.X.nnz == fx["nnz"]
    assert int(adata.obs["total_counts"].sum()) == fx["total_counts"]
    assert _digest(sorted(adata.obs_names)) == fx["barcode_set_sha256"]
    assert _digest(list(adata.var["gene_ids"])) == fx["feature_ids_sha256"]
    sf = adata.uns["spatial"][adata.obs["library_id"].iloc[0]]["scalefactors"]
    assert sf["spot_diameter_fullres"] == fx["spot_diameter_fullres"]
    assert sf["microns_per_pixel"] == fx["microns_per_pixel"]
    assert adata.uns["bin_size_um"] == fx["bin_size_um"] == 8.0
    assert int((~adata.obs["sr_in_secondary_analysis"]).sum()) == fx["n_excluded_from_analysis"]
    fmt = adata.uns["cloupe_format_info"]
    for k in ("container", "run", "matrix"):
        assert fmt[k] == fx["cloupe_format_info"][k]


def test_counts_identical_to_official_matrix(adata, official_dir):
    import h5py
    import scipy.sparse
    with h5py.File(os.path.join(official_dir, "filtered_feature_bc_matrix.h5"), "r") as f:
        g = f["matrix"]
        M = scipy.sparse.csc_matrix((g["data"][:].astype(np.int64), g["indices"][:], g["indptr"][:]),
                                    shape=tuple(g["shape"][:]))
        obc = [b.decode() for b in g["barcodes"][:]]
        ofid = [x.decode() for x in g["features"]["id"][:]]
    assert list(adata.var["gene_ids"]) == ofid
    oi = pd.Index(obc).get_indexer(adata.obs_names)
    assert (oi >= 0).all() and len(obc) == adata.n_obs
    B = M[:, oi].T.tocsr()                       # barcodes x features, in our order
    A = adata.X.astype(np.int64).tocsr()
    A.sort_indices(); B.sort_indices()
    assert (A != B).nnz == 0


def test_positions_and_grid_identical_to_official(adata, official_dir):
    pos = pd.read_parquet(os.path.join(official_dir, "spatial", "tissue_positions.parquet"))
    pos = pos.set_index("barcode").loc[adata.obs_names]
    assert np.array_equal(adata.obsm["spatial"][:, 0], pos["pxl_col_in_fullres"].to_numpy(float))
    assert np.array_equal(adata.obsm["spatial"][:, 1], pos["pxl_row_in_fullres"].to_numpy(float))
    assert np.array_equal(adata.obs["array_row"].to_numpy(), pos["array_row"].to_numpy())
    assert np.array_equal(adata.obs["array_col"].to_numpy(), pos["array_col"].to_numpy())


def test_clusterings_and_umap_match_official(adata, official_dir, fx):
    analysis = os.path.join(official_dir, "analysis")
    for name in fx["clusterings"]:
        off = pd.read_csv(os.path.join(analysis, "clustering", name, "clusters.csv")).set_index("Barcode")["Cluster"]
        k = name.replace("gene_expression_kmeans_", "").replace("_clusters", "")
        col = "sr_Graph-based" if name.endswith("graphclust") else next(
            c for c in adata.obs.columns if c.startswith("sr_") and c.endswith(f"(K={k})"))
        lab = adata.obs[col]
        assert set(lab.index[lab.isna()]) == set(adata.obs_names) - set(off.index), name
        ours = lab.loc[off.index].astype(str).str.replace("Cluster ", "", regex=False).astype(int)
        assert np.array_equal(ours.to_numpy(), off.to_numpy()), name
    u = pd.read_csv(os.path.join(analysis, "umap", "gene_expression_2_components", "projection.csv")).set_index("Barcode")
    emb = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names)
    assert len(u) == fx["n_umap_rows"]
    assert set(emb.index[emb.isna().all(axis=1)]) == set(emb.index) - set(u.index)
    assert np.abs(emb.loc[u.index].to_numpy() - u.to_numpy()).max() < 1e-12   # CSV text round-off only
