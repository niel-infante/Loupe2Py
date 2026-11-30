import pandas as pd

from loupe2py.anndata_io import _derive_sample_name, _detect_mt_pattern


def test_detect_mt_pattern_human():
    assert _detect_mt_pattern(["MT-ND1", "GAPDH", "MT-CO1"]) == "MT-"


def test_detect_mt_pattern_mouse():
    assert _detect_mt_pattern(["mt-Nd1", "Gapdh", "mt-Co1"]) == "mt-"


def test_detect_mt_pattern_fallback():
    # No MT- genes -> falls through to "mt-", even if that also matches
    # nothing (pct_counts_mt ends up 0 either way). Matches the R side.
    assert _detect_mt_pattern(["GAPDH", "ACTB"]) == "mt-"


def test_detect_mt_pattern_prefers_human():
    assert _detect_mt_pattern(["MT-ND1", "mt-Nd1"]) == "MT-"


def test_derive_sample_name_strips_dir_and_final_extension():
    assert _derive_sample_name("/path/to/sample1.cloupe") == "sample1"


def test_derive_sample_name_only_strips_final_extension():
    assert _derive_sample_name("sample.v2.cloupe") == "sample.v2"


def test_derive_sample_name_no_extension():
    assert _derive_sample_name("sample_no_ext") == "sample_no_ext"


# ---------------------------------------------------------------------------
# anndata_from_cloupe_data() on synthetic CloupeData -- no real .cloupe file.
# Labels are hostile to CSV and type inference on purpose: up to 0.5.0 they
# went through an unquoted CSV and pandas type inference ("01" -> 1, commas
# split columns). They must now arrive exactly as stored.
# ---------------------------------------------------------------------------

import numpy as np
import scipy.sparse
import pytest

from cloupe_extract.model import CloupeData, Labels
from loupe2py.anndata_io import anndata_from_cloupe_data

HOSTILE = ["01", "Tumor, invasive", 'He said "hi"', "multi\nline", "Ünïcødé ✓", "NA", "TRUE"]


def _synthetic(image=True, has_spatial=True):
    counts = scipy.sparse.csc_matrix(np.array([[1, 0, 2], [0, 3, 0], [4, 0, 5]], dtype=np.int32))
    return CloupeData(
        counts=counts,
        barcodes=["bc1", "bc2", "bc3"],
        feature_ids=["G1", "G2", "G3"],
        feature_names=["Gene1", "Gene2", "MT-CO1"],
        feature_types=["Gene Expression"] * 3,
        pxl_row=np.array([100.0, 200.0, 300.0]),
        pxl_col=np.array([10.123456789, 20.5, 30.25]),
        array_row=np.array([1, 3, 5], dtype=np.int32),
        array_col=np.array([2, 4, 6], dtype=np.int32),
        has_spatial=has_spatial,
        scalefactors={"tissue_hires_scalef": 0.5, "tissue_lowres_scalef": 0.5,
                      "spot_diameter_fullres": 32.0, "bin_size_um": 8.0},
        image=np.full((4, 6, 3), 255, dtype=np.uint8) if image else None,
        embeddings={"UMAP": np.array([[1.0, 2.0], [3.0, 4.0], [np.nan, np.nan]])},
        in_secondary_analysis=np.array([True, True, False]),
        clusterings={"Graph-based": Labels(np.array([1, 0, -1], dtype=np.int32),
                                           ["Cluster 1", "Cluster 2", "Cluster 10"])},
        celltracks={"Pathologist, v2": Labels(np.array([0, 1, 6], dtype=np.int32), HOSTILE),
                    "Region": Labels(np.array([3, -1, 4], dtype=np.int32), HOSTILE)},
        format_info={"versions": {"container": "9.0.0"}, "warnings": [],
                     "provenance": {"sample_name": "S1", "pipeline_version": None}},
    )


def test_counts_and_qc():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    assert a.X.toarray().tolist() == [[1, 0, 4], [0, 3, 0], [2, 0, 5]]
    assert (a.layers["counts"] != a.X).nnz == 0
    assert a.obs["total_counts"].tolist() == [5, 3, 7]
    assert a.obs["pct_counts_mt"].round(4).tolist() == [80.0, 0.0, round(500 / 7, 4)]


def test_positions_are_exact():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    assert a.obsm["spatial"][:, 0].tolist() == [10.123456789, 20.5, 30.25]
    assert a.obsm["spatial"][:, 1].tolist() == [100.0, 200.0, 300.0]
    assert a.obs["array_row"].tolist() == [1, 3, 5]


def test_celltrack_labels_arrive_exactly():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    assert a.obs["Pathologist, v2"].tolist() == ["01", "Tumor, invasive", "TRUE"]
    region = a.obs["Region"]
    assert region.iloc[0] == "multi\nline" and region.iloc[2] == "Ünïcødé ✓"
    assert pd.isna(region.iloc[1])
    assert list(region.cat.categories) == HOSTILE   # "NA" is a real category, not missing


def test_clusterings_keep_file_order_and_missing():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    c = a.obs["sr_Graph-based"]
    assert list(c.cat.categories) == ["Cluster 1", "Cluster 2", "Cluster 10"]
    assert c.iloc[0] == "Cluster 2" and pd.isna(c.iloc[2])


def test_excluded_barcode_flag_and_nan_embedding():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    assert a.obs["sr_in_secondary_analysis"].tolist() == [True, True, False]
    assert np.isnan(a.obsm["X_umap"][2]).all()


def test_image_and_uns():
    a = anndata_from_cloupe_data(_synthetic(), "lib1")
    sp = a.uns["spatial"]["lib1"]
    assert sp["images"]["hires"].dtype == np.float32 and sp["images"]["hires"].max() == 1.0
    assert sp["scalefactors"]["tissue_hires_scalef"] == 0.5
    assert a.uns["cloupe_provenance"] == {"sample_name": "S1"}
    assert a.uns["bin_size_um"] == 8.0


def test_no_spatial_means_no_obsm_spatial():
    a = anndata_from_cloupe_data(_synthetic(image=False, has_spatial=False), "lib1")
    assert "spatial" not in a.obsm
    assert a.uns["spatial"]["lib1"]["images"] == {}


def test_row_sums_match_scipy_including_empty_rows():
    import scipy.sparse
    from loupe2py.anndata_io import _row_sums
    rng = np.random.default_rng(0)
    dense = rng.integers(0, 9, size=(30, 12)) * (rng.random((30, 12)) < 0.3)
    dense[[0, 5, 6, 29]] = 0                       # empty rows, incl. first and last
    for dt in (np.int32, np.float32):
        X = scipy.sparse.csr_matrix(dense.astype(dt))
        for chunk in (1, 5, 1 << 24):  # rows split across many blocks, and one block
            got = _row_sums(X, chunk=chunk)
            assert got.dtype == (np.int64 if dt == np.int32 else np.float64)
            assert np.array_equal(got, dense.sum(axis=1))
    assert _row_sums(scipy.sparse.csr_matrix((3, 4), dtype=np.int32)).tolist() == [0, 0, 0]


def test_duplicate_gene_names_made_unique_without_a_warning():
    import dataclasses, warnings
    import anndata as ad
    d = dataclasses.replace(_synthetic(), feature_names=["Gene1", "Gene1", "MT-CO1"])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a = anndata_from_cloupe_data(d, "L")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = ad.AnnData(X=d.counts.T.tocsr(), var=pd.DataFrame(index=["Gene1", "Gene1", "MT-CO1"]))
        ref.var_names_make_unique()
    assert list(a.var_names) == list(ref.var_names) == ["Gene1", "Gene1-1", "MT-CO1"]
