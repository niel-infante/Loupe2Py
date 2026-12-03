"""Table 1b, Python front end: Loupe Browser annotations vs. Loupe Browser's own export.

    python paper/table1_annotations.py      -> results/table1b_python.json

The public Mouse Ovary cell-segmentation .cloupe was annotated in Loupe
Browser 9.1.0 with cell tracks whose labels are hostile to CSV files and type
inference: a comma, double and back quotes, leading and trailing spaces, a
leading-zero name, "NA", "TRUE", a track named '"', Unicode, two renamed
clusters, and a group made from a filter. Each track was then exported from
Loupe Browser as CSV. This compares, for every exported track and every
barcode, the label loupe2py returns with the label in Loupe Browser's file,
character for character, and checks that the barcodes Loupe Browser leaves
unlabelled are exactly the ones loupe2py marks missing.

Loupe Browser stores renamed clusters as a separate track, "<clustering>
(Override)", and exports that track under the clustering's own name; the
comparison follows it. It also lists what else Loupe Browser saved into the
file (filters, gene lists, image settings) and which of it is imported.
"""
import csv
import glob
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

with open(os.path.join(C.HERE, "samples.json")) as _f:
    ANNOT = json.load(_f)["_annotated"]


def read_export(path):
    """Loupe Browser's CSV, as text: no type inference, no NA strings, so
    "01", "NA" and "TRUE" stay the strings they are. Returns (track name,
    Series barcode -> label; '' = exported but unlabelled)."""
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    header, body = rows[0], rows[1:]
    assert header[0] == "Barcode" and len(header) == 2, header
    return header[1], pd.Series([r[1] for r in body], index=[r[0] for r in body], dtype=object)


def match_column(track, columns):
    """Our obs column for an exported track: the override track for a renamed
    clustering, else the track, else the Space Ranger clustering."""
    for c in (f"{track} (Override)", track, f"sr_{track}"):
        if c in columns:
            return c
    return None


def compare(ours, exported):
    """ours: Series barcode -> label or NaN. exported: barcode -> label or ''."""
    labelled = exported[exported != ""]
    unlabelled_in_export = exported.index[exported == ""]
    mine = ours.reindex(labelled.index)
    label_mismatch = int((mine.astype(object).where(mine.notna(), None) != labelled).sum())
    if len(unlabelled_in_export):            # export included unlabelled barcodes
        expected_missing = set(unlabelled_in_export)
    else:                                    # export left them out
        expected_missing = set(ours.index) - set(labelled.index)
    missing = set(ours.index[ours.isna()])
    return {"exported_rows": len(exported), "labelled": len(labelled),
            "includes_unlabelled": bool(len(unlabelled_in_export)),
            "labels": sorted(set(labelled)),
            "label_mismatches": label_mismatch,
            "missing_set_identical": missing == expected_missing,
            "barcodes_not_in_cloupe": int((~labelled.index.isin(ours.index)).sum())}


def run():
    from cloupe_extract._vendor.cloupe import Cloupe
    from loupe2py import cloupe_to_anndata
    path = C.path(ANNOT["cloupe"])
    C.require(ANNOT["cloupe"], ANNOT["exports"])
    a = cloupe_to_anndata(path, include_image=False)
    res = {"sample": ANNOT["title"], "loupe_browser": ANNOT["loupe_browser"],
           "cloupe_file": os.path.basename(path), "n_barcodes": a.n_obs,
           "cloupe_format_info": dict(a.uns["cloupe_format_info"]), "tracks": []}
    for f in sorted(glob.glob(os.path.join(C.path(ANNOT["exports"]), "*.csv"))):
        track, exported = read_export(f)
        col = match_column(track, a.obs.columns)
        row = {"export_file": os.path.basename(f), "track": track, "column": col}
        if col is None:
            row["error"] = "no matching column"
        else:
            row.update(compare(a.obs[col].astype(object), exported))
            row["identical"] = (row["label_mismatches"] == 0 and row["missing_set_identical"]
                                and row["barcodes_not_in_cloupe"] == 0)
        # What a default CSV reader would have done to Loupe Browser's own export
        default = pd.read_csv(f).iloc[:, 1]
        row["pandas_default_reads_as_missing"] = int(default.isna().sum()) - int((exported == "").sum())
        res["tracks"].append(row)
        print(f"  {os.path.basename(f):38s} -> {col!r:32s} "
              f"{'identical' if row.get('identical') else 'DIFFERS'}")
    # What Loupe Browser saved: user-content sections, original vs annotated.
    orig = Cloupe(C.path(ANNOT["original"]), load_csr=False).next_index_block or {}
    mine = Cloupe(path, load_csr=False).next_index_block or {}
    res["saved_sections"] = {
        "original": sorted(k for k, v in orig.items() if v and k not in ("Uuid", "FormatVersion")),
        "annotated": sorted(k for k, v in mine.items() if v and k not in ("Uuid", "FormatVersion")),
        "imported": ["CellTracks"],
    }
    return res


if __name__ == "__main__":
    C.write_json(run(), "table1b_python.json")
