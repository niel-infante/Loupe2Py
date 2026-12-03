# Opt-in: 55 um Visium (v1, CytAssist 6.5 mm and 11 mm) .cloupe files against Space Ranger's
# own output for the same run, on six public 10x samples. Get the data with
# paper/00_download.sh tableS1, then:
#   LOUPE2PY_SPOTS_TEST_DIR=<data>/phase4 pytest tests/test_integration_spots.py
#
# The grid indices come from cloupe_extract's per-slide-type tables, each built
# from ONE of these samples; the other sample of each type is held out, so it
# validates the table rather than restating it.

import glob
import os

import numpy as np
import pandas as pd
import pytest

spots_dir = os.environ.get("LOUPE2PY_SPOTS_TEST_DIR", "")
pytestmark = pytest.mark.skipif(not spots_dir, reason="Set LOUPE2PY_SPOTS_TEST_DIR to run the 55 um test")

SAMPLES = {   # sample: (slide type, held out from the grid table?)
    "V1_Adult_Mouse_Brain": ("v1", False),
    "Visium_FFPE_Mouse_Brain_IF": ("v1", True),
    "CytAssist_FFPE_Human_Breast_Cancer": ("v4", False),
    "CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer": ("v4", True),
    "CytAssist_11mm_FFPE_Human_Kidney": ("v5", False),
    "CytAssist_11mm_FFPE_Human_Lung_Cancer": ("v5", True),
}


def _official_positions(sample):
    f = glob.glob(os.path.join(spots_dir, sample, "official", "spatial", "tissue_positions*.csv"))[0]
    pos = pd.read_csv(f, header=None if f.endswith("_list.csv") else 0)
    pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    return pos.set_index("barcode")


@pytest.mark.parametrize("sample", list(SAMPLES))
def test_55um_file_reads_by_default_and_matches_space_ranger(sample):
    import h5py
    import scipy.sparse
    from loupe2py import cloupe_to_anndata
    path = os.path.join(spots_dir, sample, f"{sample}_cloupe.cloupe")
    if not os.path.exists(path):
        pytest.skip(f"{path} not found")
    a = cloupe_to_anndata(path, include_image=False)              # default checks
    slide, held_out = SAMPLES[sample]
    assert a.uns["cloupe_format_info"]
    pos = _official_positions(sample).loc[a.obs_names]
    assert (pos["in_tissue"] == 1).all()
    assert np.array_equal(a.obs["array_row"].to_numpy(), pos["array_row"].to_numpy()), (sample, held_out)
    assert np.array_equal(a.obs["array_col"].to_numpy(), pos["array_col"].to_numpy()), (sample, held_out)
    assert np.array_equal(a.obsm["spatial"], pos[["pxl_col", "pxl_row"]].to_numpy(float))
    assert "bin_size_um" not in a.uns

    with h5py.File(os.path.join(spots_dir, sample, "official", "filtered_feature_bc_matrix.h5"), "r") as f:
        g = f["matrix"]
        M = scipy.sparse.csc_matrix((g["data"][:].astype(np.int64), g["indices"][:], g["indptr"][:]),
                                    shape=tuple(g["shape"][:]))
        obc = [b.decode() for b in g["barcodes"][:]]
        ofid = [x.decode() for x in g["features"]["id"][:]]
    assert list(a.var["gene_ids"]) == ofid
    B = M[:, pd.Index(obc).get_indexer(a.obs_names)].T.tocsr()
    assert (a.X.astype(np.int64).tocsr() != B).nnz == 0
