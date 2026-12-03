# Opt-in: Loupe Browser annotations against Loupe Browser's own CSV export.
#
# The directory holds a .cloupe saved by Loupe Browser with user cell tracks
# (and renamed clusters), plus Loupe Browser's export of each track as
# "<track>.csv" (Barcode,<track>). Used with the public Mouse Ovary
# cell-segmentation file annotated in Loupe Browser 9.1.0 (paper Table 1b;
# labels with commas, quotes, back quotes, leading/trailing spaces, "NA",
# "TRUE", a track named '"', Unicode). Run:
#   LOUPE2PY_ANNOTATED_TEST_DIR=<data>/annotated pytest tests/test_integration_annotations.py

import csv
import glob
import os

import pandas as pd
import pytest

annot_dir = os.environ.get("LOUPE2PY_ANNOTATED_TEST_DIR", "")
pytestmark = pytest.mark.skipif(
    not annot_dir, reason="Set LOUPE2PY_ANNOTATED_TEST_DIR to run the Loupe Browser annotation test")


def _exports():
    return sorted(glob.glob(os.path.join(annot_dir, "*.csv")))


@pytest.fixture(scope="module")
def adata():
    from loupe2py import cloupe_to_anndata
    cloupes = glob.glob(os.path.join(annot_dir, "*.cloupe"))
    if len(cloupes) != 1:
        pytest.skip(f"expected exactly one .cloupe in {annot_dir}")
    return cloupe_to_anndata(cloupes[0], include_image=False)


def test_every_exported_track_arrives_exactly(adata):
    assert _exports(), f"no CSV exports in {annot_dir}"
    for path in _exports():
        with open(path, newline="", encoding="utf-8") as f:   # plain text: "NA" stays "NA"
            rows = list(csv.reader(f))
        assert rows[0][0] == "Barcode" and len(rows[0]) == 2
        track = rows[0][1]
        exported = pd.Series([r[1] for r in rows[1:]], index=[r[0] for r in rows[1:]], dtype=object)
        # Renamed clusters are Loupe Browser's "<clustering> (Override)" track,
        # exported under the clustering's own name.
        col = next(c for c in (f"{track} (Override)", track) if c in adata.obs.columns)
        ours = adata.obs[col].astype(object)
        labelled = exported[exported != ""]
        assert (ours.loc[labelled.index] == labelled).all(), os.path.basename(path)
        expected_missing = (set(exported.index[exported == ""]) if (exported == "").any()
                            else set(adata.obs_names) - set(labelled.index))
        assert set(ours.index[ours.isna()]) == expected_missing, os.path.basename(path)


def test_space_ranger_clustering_keeps_its_own_names_next_to_the_override(adata):
    if "Graph-based (Override)" not in adata.obs.columns:
        pytest.skip("no renamed clusters in this file")
    sr = adata.obs["sr_Graph-based"].dropna().astype(str)
    assert sr.str.match(r"^Cluster \d+$").all()
    # Same partition: renaming changes names, not membership.
    ov = adata.obs.loc[sr.index, "Graph-based (Override)"].astype(str)
    assert (pd.crosstab(sr, ov) > 0).sum(axis=1).max() == 1
