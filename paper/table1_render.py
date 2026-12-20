"""Render Table 1 from results/table1_python.json and results/table1_r.json.

    python paper/table1_render.py     -> results/table1.md, results/table1.tsv

Each cell states the value once when both front ends agree and
both values, each named, when they do not, so a disagreement cannot hide.
"""
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

FOOTNOTE = """\
Both front ends were run with default arguments: loupe2py `cloupe_to_anndata()` (polygons from
`cloupe_to_spatialdata()`) and Loupe2R `cloupe_to_seurat()`. Each was compared with the official
Space Ranger output of the same run, read independently: the 10x HDF5 matrix (h5py, int64 /
`Seurat::Read10X_h5`), `tissue_positions.parquet` (pandas / arrow), `cell_segmentations.geojson`
(json + shapely / sf + GEOS), and `analysis/` CSVs. Every value applies to both Loupe2R and Loupe2Py unless a front end is named.
**Barcodes, features:** set equality with the official filtered matrix; features also in the same
order. **Count matrix:** entries that differ, over every barcode × feature after aligning by
barcode and feature ID. **Grid indices:** `array_row`/`array_col` equal to the official ones;
exact by construction, since they are parsed from the bin barcode. **Positions:** max |Δ| of
`pxl_row`/`pxl_col` in full-resolution pixels (µm). For cells, the position is the polygon
centroid, compared with an independent centroid of the official polygon; differences are
floating-point round-off. **Scale factors:** relative difference from `scalefactors_json.json`.
**Clusterings:** Space Ranger graph-based and k-means (K = 2–10) clusterings with identical
partition and labels. Barcodes Space Ranger excluded from secondary analysis carry no label,
matching their absence from its CSVs. **UMAP:** max |Δ| from `projection.csv`; the CSV is decimal
text, so ~1e-15 is round-off. Barcodes with NaN coordinates are exactly those absent from the CSV.
**Cell polygons:** cells whose vertex arrays equal the official polygon's exactly.
**Native image:** every pixel of the full-resolution image reconstructed from the .cloupe tile
pyramid, compared with the source microscope image given to Space Ranger (the `.btf` 10x
publishes with each dataset). **Downsampled image:** the image reconstructed at Space Ranger's hires scale from the .cloupe
pyramid's coarser levels, against `tissue_hires_image.png`: max phase-correlation offset over a
3 × 3 grid of 192 px patches across the capture area, in full-resolution pixels (µm), and in
pixels of the hires image. Both are resampled copies of the same source image; residual offsets
come from the pyramid's coarse levels, which in some files depart from exact 2× halving by up to
about one level pixel. Both image rows are measured once
because both front ends use the same image code.
"""


def n(x):
    return f"{int(x):,}"


def g(x):
    if x == 0:
        return "0"
    return f"{x:.1e}" if abs(x) < 1e-3 else f"{x:.2f}"


def both(py, r, fmt):
    """Format one metric from the Python and R results."""
    a = fmt(py) if py is not None else None
    b = fmt(r) if r is not None else None
    if a is not None and b is not None:
        return a if a == b else f"Python: {a}; R: {b}"
    if a is not None:
        return f"{a} (Python)"
    return f"{b} (R)" if b is not None else "n/a"


def rows_for(py, r):
    out = {}
    get = lambda d, *ks: _get(d, ks)

    out["Barcodes"] = both(py, r, lambda d: (
        f"{n(get(d, 'barcodes', 'cloupe'))} of {n(get(d, 'barcodes', 'official'))}; "
        + ("identical set" if get(d, "barcodes", "identical_set") else
           f"{n(get(d, 'barcodes', 'only_cloupe'))} only in .cloupe, "
           f"{n(get(d, 'barcodes', 'only_official'))} only official")))
    out["Features"] = both(py, r, lambda d: (
        f"{n(get(d, 'features', 'cloupe'))}; " + (
            "identical, same order" if (get(d, "features", "identical_order")
                                        or get(d, "features", "identical_names_in_order"))
            else "DIFFER")))
    out["Count matrix: differing entries"] = both(py, r, lambda d: (
        f"{n(get(d, 'matrix', 'differing_entries'))} of {n(get(d, 'matrix', 'entries_compared'))}"))
    out["Nonzero entries; total counts"] = both(py, r, lambda d: (
        f"{n(get(d, 'matrix', 'nnz_cloupe'))} = {n(get(d, 'matrix', 'nnz_official'))}; "
        f"{n(get(d, 'matrix', 'total_counts_cloupe'))} = {n(get(d, 'matrix', 'total_counts_official'))}"
        if get(d, "matrix", "nnz_cloupe") == get(d, "matrix", "nnz_official") else
        f"{n(get(d, 'matrix', 'nnz_cloupe'))} vs {n(get(d, 'matrix', 'nnz_official'))}"))

    def arr(d):
        a = d.get("array")
        if isinstance(a, str):
            return "n/a (cells have no grid)"
        return (f"{n(a['row_exact'])} / {n(a['col_exact'])} of {n(a['compared'])} exact; "
                "by construction")
    out["Grid indices (array_row / array_col)"] = both(py, r, arr)

    def pos(d):
        p = d["positions"]
        return f"{g(p['max_abs_diff_px'])} px ({g(p['max_abs_diff_um'])} µm), {n(p['compared'])} compared"
    out["Positions: max |Δ|"] = both(py, r, pos)

    parts = []
    for k, lab in (("spot_diameter_fullres", "spot diameter"), ("microns_per_pixel", "µm/px"),
                   ("bin_size_um", "bin size")):
        vals = []
        for d in (py, r):
            v = ((d or {}).get("scalefactors") or {}).get(k)
            vals.append(g(v["rel_diff"]) if isinstance(v, dict) and v.get("rel_diff") is not None else None)
        if vals[0] is None and vals[1] is None:
            continue
        if vals[0] == vals[1]:
            parts.append(f"{lab} {vals[0]}")
        elif vals[1] is None:
            parts.append(f"{lab} {vals[0]} (Python; not stored by Seurat)")
        else:
            parts.append(f"{lab} Python {vals[0]}, R {vals[1]}")
    out["Scale factors: relative difference"] = ", ".join(parts) if parts else "n/a"

    def cl(d):
        c = d["clusterings"]
        det = list(c["detail"].values())
        un = {v.get("unassigned_cloupe") for v in det}
        omit_ok = all(v.get("unassigned_are_official_omissions") for v in det)
        s = f"{c['identical']} of {c['total']} identical"
        if un and un != {0}:
            s += f"; {n(max(un))} unlabelled = Space Ranger's omissions" if omit_ok else "; unlabelled set DIFFERS"
        return s
    out["Clusterings (graph-based, k-means K=2–10)"] = both(py, r, cl)

    def um(d):
        u = d.get("umap")
        if not isinstance(u, dict):
            return None
        s = f"max |Δ| {g(u['max_abs_diff'])}"
        if u["nan_rows"]:
            s += (f"; {n(u['nan_rows'])} NaN = official omissions" if u["nan_set_equals_official_omissions"]
                  else "; NaN set DIFFERS")
        return s
    out["UMAP"] = both(py, r, um)

    def poly(d):
        p = d.get("polygons")
        if isinstance(p, str):
            return "n/a (binned)"
        s = f"{n(p['identical'])} of {n(p['cloupe_polygons'])} vertex-identical"
        if p.get("only_official"):
            s += f" ({n(p['only_official'])} official polygons are cells outside the filtered matrix)"
        return s
    out["Cell polygons"] = both(py, r, poly)

    def ua(d):
        tr = (d.get("user_annotations") or {}).get("celltracks") if isinstance(d, dict) else None
        return ("none in this file; see Supplementary Table S3" if not tr else ", ".join(tr)) if tr is not None else None
    out["User annotations (Loupe Browser cell tracks)"] = both(py, None, ua).replace(" (Python)", "")
    ni = (py or {}).get("native_image")
    out["Native image vs source image: differing pixels"] = (
        f"{n(ni['differing_pixels'])} of {n(ni['pixels'])} ({ni['size'][0]:,} × {ni['size'][1]:,})"
        if isinstance(ni, dict) and ni.get("status") == "compared" else
        (ni.get("status") if isinstance(ni, dict) else (ni or "n/a")))
    reg = (py or {}).get("registration")
    out["Downsampled image vs Space Ranger hires: max offset"] = (
        f"{reg['max_offset_px']:.2f} px ({reg['max_offset_um']:.2f} µm; "
        f"{reg['max_offset_px'] * reg['hires_scalef_json']:.2f} px of the hires image)" if reg else "n/a")
    return out


def _get(d, ks):
    for k in ks:
        if not isinstance(d, dict):
            return None
        d = d.get(k)
    return d


def main():
    py = json.load(open(os.path.join(C.RESULTS, "table1_python.json")))
    rp = os.path.join(C.RESULTS, "table1_r.json")
    r = json.load(open(rp)) if os.path.exists(rp) else {}
    keys = [k for k in C.SAMPLES if k in py or k in r]
    cols = {k: rows_for(py.get(k), r.get(k)) for k in keys}
    metrics = list(next(iter(cols.values())))

    def header(k):
        s = C.SAMPLES[k]
        d = py.get(k) or r.get(k)
        sv = d.get("software_version", "?").replace("spaceranger-", "Space Ranger ")
        return f"{s['title']}<br>{s['mode'].replace(' um', ' µm')}<br>`{s['dataset_id']}`, {sv}"

    lines = ["**Table 1.** Concordance of Loupe2Py and Loupe2R output with official Space Ranger "
             "output for the same run.", "",
             "| Metric | " + " | ".join(header(k) for k in keys) + " |",
             "|---|" + "---|" * len(keys)]
    for m in metrics:
        lines.append(f"| {m} | " + " | ".join(cols[k][m] for k in keys) + " |")
    lines += ["", FOOTNOTE]
    vers = []
    anyp = next(iter(py.values()), {}).get("versions") if py else None
    if anyp:
        vers.append(", ".join(f"{k} {v}" for k, v in anyp.items()))
    if r:
        any_r = next(iter(r.values()))
        vers.append(f"Loupe2R {any_r.get('loupe2r_version')}, Seurat {any_r.get('seurat_version')}")
    lines.append("Software: " + "; ".join(vers) if vers else "")
    md = "\n".join(lines) + "\n"
    os.makedirs(C.RESULTS, exist_ok=True)
    with open(os.path.join(C.RESULTS, "table1.md"), "w") as f:
        f.write(md)
    with open(os.path.join(C.RESULTS, "table1.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["metric"] + [f"{C.SAMPLES[k]['title']} ({C.SAMPLES[k]['mode']})" for k in keys])
        for m in metrics:
            w.writerow([m] + [cols[k][m] for k in keys])
    md += "\n" + table1b()
    with open(os.path.join(C.RESULTS, "table1.md"), "w") as f:
        f.write(md)
    print(md)


FOOTNOTE_1B = """\
The public Mouse Ovary cell-segmentation `.cloupe` (Space Ranger 4.1.0) was annotated in Loupe
Browser {lb}: cell tracks were created with labels chosen to break CSV files and type
inference, cells were selected by drawing on the tissue (`New Group`), two clusters were
renamed, and a group was made from a filter. Each track was then
exported from Loupe Browser as CSV, and the label each front end returns was compared with
Loupe Browser's, for every barcode, character for character. The exports were read as plain
text, because a default CSV reader turns labels such as `NA` into missing values: pandas'
`read_csv()` does so for {na_loss} labelled cells here. **Unlabelled:** Loupe Browser's export either omits unlabelled cells or writes
them with an empty label. The cells each front end leaves missing are exactly those. Loupe
Browser stores renamed clusters as a separate track, `Graph-based (Override)`, and exports it
under the clustering's name. Both front ends import it next to `sr_Graph-based`, which keeps
Space Ranger's names. Loupe Browser also saved {extra}, which are not imported.
"""


def _labels_cell(labels):
    def show(x):
        return "``" + json.dumps(x, ensure_ascii=False) + "``"
    odd = [x for x in labels if x != x.strip() or any(c in x for c in ',"\'`') or not x.isascii()
           or x in ("NA", "TRUE", "FALSE") or x[:1].isdigit()]
    if len(labels) <= 4:
        return ", ".join(show(x) for x in labels)
    pick = (odd or labels)[:3]
    return f"{len(labels)} labels, incl. " + ", ".join(show(x) for x in pick)


def table1b():
    pp = os.path.join(C.RESULTS, "table1b_python.json")
    if not os.path.exists(pp):
        return ""
    py = json.load(open(pp))
    rp = os.path.join(C.RESULTS, "table1b_r.json")
    r = {t["export_file"]: t for t in json.load(open(rp))["tracks"]} if os.path.exists(rp) else {}
    ok = lambda t: "identical" if t and t.get("identical") else ("DIFFERS" if t else "n/a")
    lines = [f"**Supplementary Table S3.** Loupe Browser annotations: each front end against Loupe Browser's "
             f"own export ({py['sample']}; {py['n_barcodes']:,} cells).", "",
             "| Exported track | Labels as stored | Cells labelled | Export includes unlabelled | "
             "Python | R |", "|---|---|---|---|---|---|"]
    rows = []
    for t in py["tracks"]:
        name = t["track"] + (" (renamed clusters)" if t["column"].endswith("(Override)") else "")
        row = ["``" + json.dumps(name, ensure_ascii=False) + "``", _labels_cell(t["labels"]),
               f"{t['labelled']:,}", "yes" if t["includes_unlabelled"] else "no",
               ok(t), ok(r.get(t["export_file"]))]
        rows.append(row)
        lines.append("| " + " | ".join(row) + " |")
    ss = py["saved_sections"]
    extra = [x for x in ss["annotated"] if x not in ss["imported"]]
    names = {"BoolFilters": "the filter", "GeneLists": "gene lists", "SpatialImageSettings": "image display settings"}
    ex = [names.get(x, x) for x in extra]
    ex = ", ".join(ex[:-1]) + " and " + ex[-1] if len(ex) > 1 else "".join(ex)
    na_loss = sum(t.get("pandas_default_reads_as_missing", 0) for t in py["tracks"]
                  if not t["includes_unlabelled"])
    lines += ["", FOOTNOTE_1B.format(lb=py["loupe_browser"], extra=ex, na_loss=f"{na_loss:,}")]
    with open(os.path.join(C.RESULTS, "table1b.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["track", "labels", "cells_labelled", "export_includes_unlabelled", "python", "r"])
        w.writerows(rows)
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    main()
