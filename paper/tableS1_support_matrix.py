"""Supplementary Table S1: which .cloupe files the tools support, with evidence.

    python paper/tableS1_support_matrix.py            -> results/tableS1.json, tableS1.md, tableS1.tsv
    python paper/tableS1_support_matrix.py --render   re-render .md/.tsv from tableS1.json (no data)

For every public sample (paper/datasets.tsv): what the file holds and which
format versions (survey_cloupe.py); whether read_cloupe() accepts it with its
default checks (format-version guard, layout check); and, where Space
Ranger's official output was downloaded, concordance with it
(concordance_check.py, run with both checks off so refused files are measured
too) plus image registration against tissue_hires_image.png
(registration_check.py).

Status:
  validated      accepted by default, and every compared quantity exact
  reads          accepted by default; no official output to compare with
  refused        refused by default (the row says why, and what matched anyway)
"""
import json
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

P4 = "phase4"
ENTRIES = [
    # key, data type, sample, Space Ranger (CDN release dir), .cloupe, official outs dir
    ("crc", "Visium HD, 8 µm bins, H&E", "Human Colorectal Cancer FFPE", "4.0.1",
     "crc_dataset/cloupe_008um.cloupe", "crc_dataset"),
    ("kidney", "Visium HD, cell segmentation, H&E", "Human Kidney FFPE", "4.0.1",
     "kidney_cellseg/cloupe_cell.cloupe", "kidney_cellseg/official"),
    ("ovary_bins", "Visium HD 3′, 8 µm bins", "Mouse Ovary", "4.1.0",
     f"{P4}/Visium_HD_3prime_Mouse_Ovary/Visium_HD_3prime_Mouse_Ovary_cloupe_008um.cloupe",
     f"{P4}/Visium_HD_3prime_Mouse_Ovary/official"),
    ("ovary_cells", "Visium HD 3′, cell segmentation", "Mouse Ovary", "4.1.0",
     f"{P4}/Visium_HD_3prime_Mouse_Ovary/Visium_HD_3prime_Mouse_Ovary_cloupe_cell.cloupe",
     f"{P4}/Visium_HD_3prime_Mouse_Ovary/official"),
    ("hd_breast_if", "Visium HD, 8 µm bins, 16-bit IF (3 channels)", "Human Breast Cancer FFPE", "3.1.2",
     f"{P4}/Visium_HD_Human_Breast_Cancer_FFPE/Visium_HD_Human_Breast_Cancer_FFPE_cloupe_008um.cloupe",
     f"{P4}/Visium_HD_Human_Breast_Cancer_FFPE/official"),
    ("colon_11mm", "Visium HD 11 mm, cell segmentation (1.3 M cells)",
     "Human Colon Cancer Fresh Frozen", "4.1.0",
     f"{P4}/Visium_HD_11mm_Human_Colon_Cancer_Fresh_Frozen/"
     "Visium_HD_11mm_Human_Colon_Cancer_Fresh_Frozen_cloupe_cell.cloupe",
     f"{P4}/Visium_HD_11mm_Human_Colon_Cancer_Fresh_Frozen/official"),
    ("v1_brain", "Visium v1, 55 µm spots, H&E", "Adult Mouse Brain", "1.1.0",
     f"{P4}/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_cloupe.cloupe", f"{P4}/V1_Adult_Mouse_Brain/official"),
    ("v1_ffpe_if", "Visium v1 FFPE, 55 µm spots, IF", "Mouse Brain FFPE IF", "1.3.0",
     f"{P4}/Visium_FFPE_Mouse_Brain_IF/Visium_FFPE_Mouse_Brain_IF_cloupe.cloupe",
     f"{P4}/Visium_FFPE_Mouse_Brain_IF/official"),
    ("cytassist", "CytAssist, 55 µm spots", "Human Breast Cancer FFPE", "2.0.0",
     f"{P4}/CytAssist_FFPE_Human_Breast_Cancer/CytAssist_FFPE_Human_Breast_Cancer_cloupe.cloupe",
     f"{P4}/CytAssist_FFPE_Human_Breast_Cancer/official"),
    ("cytassist_protein", "CytAssist, 55 µm spots, gene + protein, 16-bit IF",
     "Human Breast Cancer FFPE (protein)", "2.1.0",
     f"{P4}/CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer/"
     "CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer_cloupe.cloupe",
     f"{P4}/CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer/official"),
    ("cytassist_11mm_kidney", "CytAssist 11 mm, 55 µm spots", "Human Kidney FFPE (11 mm)", "2.0.1",
     f"{P4}/CytAssist_11mm_FFPE_Human_Kidney/CytAssist_11mm_FFPE_Human_Kidney_cloupe.cloupe",
     f"{P4}/CytAssist_11mm_FFPE_Human_Kidney/official"),
    ("cytassist_11mm_lung", "CytAssist 11 mm, 55 µm spots", "Human Lung Cancer FFPE (11 mm)", "2.0.1",
     f"{P4}/CytAssist_11mm_FFPE_Human_Lung_Cancer/CytAssist_11mm_FFPE_Human_Lung_Cancer_cloupe.cloupe",
     f"{P4}/CytAssist_11mm_FFPE_Human_Lung_Cancer/official"),
]

# Where each sample comes from: (10x dataset ID, the 10x dataset page). All CC BY 4.0.
_CDN = "https://cf.10xgenomics.com/samples/spatial-exp"
SOURCES = {
    "crc": ("Visium_HD_Human_Colon_Cancer",
            "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc"),
    "kidney": ("Visium_HD_Human_Kidney_FFPE",
               "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe"),
    "ovary_bins": ("Visium_HD_3prime_Mouse_Ovary",
                   "https://www.10xgenomics.com/datasets/visium-hd-three-prime-mouse-ovary-fresh-frozen"),
    "ovary_cells": ("Visium_HD_3prime_Mouse_Ovary",
                    "https://www.10xgenomics.com/datasets/visium-hd-three-prime-mouse-ovary-fresh-frozen"),
    "hd_breast_if": ("Visium_HD_Human_Breast_Cancer_FFPE",
                     "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-breast-cancer-ffpe-if"),
    "colon_11mm": ("Visium_HD_11mm_Human_Colon_Cancer_Fresh_Frozen",
                   "https://www.10xgenomics.com/datasets/visium-hd-cytassist-11mm-human-colon-cancer-HE"),
    "v1_brain": ("V1_Adult_Mouse_Brain",
                 "https://www.10xgenomics.com/datasets/mouse-brain-section-coronal-1-standard-1-1-0"),
    "v1_ffpe_if": ("Visium_FFPE_Mouse_Brain_IF",
                   "https://www.10xgenomics.com/datasets/adult-mouse-brain-if-stained-ffpe-1-standard-1-3-0"),
    # TODO: dataset page not yet found; this is the sample's download directory.
    "cytassist": ("CytAssist_FFPE_Human_Breast_Cancer",
                  f"{_CDN}/2.0.0/CytAssist_FFPE_Human_Breast_Cancer/"),
    "cytassist_protein": ("CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer",
                          "https://www.10xgenomics.com/datasets/gene-and-protein-expression-library-of-human-breast-cancer-cytassist-ffpe-2-standard"),
    "cytassist_11mm_kidney": ("CytAssist_11mm_FFPE_Human_Kidney",
                              "https://www.10xgenomics.com/datasets/human-kidney-11-mm-capture-area-ffpe-2-standard"),
    "cytassist_11mm_lung": ("CytAssist_11mm_FFPE_Human_Lung_Cancer",
                            "https://www.10xgenomics.com/datasets/human-lung-cancer-11-mm-capture-area-ffpe-2-standard"),
}


def _md_cell(s):
    """A markdown table cell: escape the pipes in text like 'max |Δ|'."""
    return str(s).replace("|", "\\|")


def key_sample(rel):
    """The 10x sample name in a phase4/<sample>/... path."""
    parts = rel.split("/")
    return parts[1] if parts[0] == "phase4" and len(parts) > 1 else None


def run_one(entry):
    import concordance_check
    import registration_check
    import survey_cloupe
    key, dtype, sample, sr, rel, off = entry
    path = C.path(rel)
    r = {"key": key, "data_type": dtype, "sample": sample, "spaceranger": sr,
         "file": os.path.basename(rel), "size_gb": round(os.path.getsize(path) / 1e9, 2)}
    sv = survey_cloupe.survey(path)
    r["survey"] = {k: sv[k] for k in ("format_versions", "version_guard", "barcode_style", "barcode_suffixes",
                                      "n_barcodes", "n_features", "feature_type_rows", "has_cellsegs",
                                      "n_tile_sets", "spatial_images", "clusterings", "user_celltracks")}
    r["survey"]["tile_modes"] = sorted({(t.get("sample_tile") or {}).get("mode") for t in sv["tile_sets"]} - {None})
    from cloupe_extract._vendor.cloupe import Cloupe
    from cloupe_extract.extract import _LAYOUT_REFUSALS, detect_layout, identify_spot_slide, spot_grids
    cl = Cloupe(path, load_csr=False)
    layout, details = detect_layout(cl)
    r["layout"] = {"layout": layout, **details}
    slide = identify_spot_slide(cl.matrices[0]["Barcodes"]) if layout == "visium_spots" else None
    if slide:
        m = spot_grids()[slide]["meta"]
        r["spot_slide"] = {"type": slide, "chemistry": m["chemistry_description"],
                           "grid_built_from": m["source_dataset"],
                           "held_out": key_sample(rel) != m["source_dataset"]}
    refused = []
    if sv["version_guard"] != "accepted":
        refused.append("format version")
    if layout in _LAYOUT_REFUSALS and not slide:
        refused.append({"visium_spots": "55 µm, unknown slide type", "multi_library": "multi-library"}.get(layout, layout))
    r["refused_by"] = refused
    if off:
        t0 = time.time()
        r["concordance"] = concordance_check.compare(path, C.path(off))
        r["concordance_s"] = round(time.time() - t0, 1)
        spd = _spatial_dir(C.path(off), r["concordance"])
        if spd:
            try:
                sfj = (r["concordance"].get("official_files") or {}).get("scalefactors")
                reg = registration_check.measure(path, spd, verbose=False, scalefactors=sfj)
                reg.pop("patches", None)
                r["registration"] = reg
            except Exception as e:  # report, don't stop
                r["registration"] = f"error: {type(e).__name__}: {e}"
    return r


def _spatial_dir(off_dir, conc):
    sf = (conc.get("official_files") or {}).get("scalefactors")
    cands = [os.path.dirname(sf)] if sf else []
    cands += [os.path.join(off_dir, "spatial")]
    for c in cands:
        if c and os.path.exists(os.path.join(c, "tissue_hires_image.png")):
            return c
    return None


def summarize(r):
    c = r.get("concordance")
    out = {"status": None, "evidence": []}
    if r["refused_by"]:
        out["status"] = "refused (" + ", ".join(r["refused_by"]) + ")"
    elif not c:
        out["status"] = "reads (no official output compared)"
    if c:
        ev = out["evidence"]
        b = c.get("barcodes", {})
        m = c.get("matrix", {})
        if isinstance(b, dict):
            ev.append(f"barcodes {'identical' if b.get('set_equal') else 'DIFFER'} ({b.get('cloupe'):,})")
        if isinstance(m, dict):
            ev.append(f"matrix {m['differing_entries']:,} of {m['cells_compared']:,} entries differ")
        p = c.get("positions")
        if isinstance(p, dict):
            ev.append(f"positions max |Δ| {max(p['max_abs_dx_px'], p['max_abs_dy_px']):g} px")
        a = c.get("array")
        if isinstance(a, dict):
            ex = a["row_exact_frac"] == 1 and a["col_exact_frac"] == 1
            ev.append("array indices exact" if ex else
                      ("array indices not set (0)" if a.get("cloupe_all_zero") else
                       f"array indices {a['row_exact_frac']:.3f}/{a['col_exact_frac']:.3f} exact"))
        cl = c.get("clusters")
        if isinstance(cl, dict) and cl:
            ok = sum(1 for v in cl.values() if isinstance(v, dict) and v.get("labels_identical"))
            ev.append(f"clusterings {ok}/{len(cl)} identical")
        u = c.get("umap")
        if isinstance(u, dict):
            ev.append(f"UMAP max |Δ| {u['max_abs_diff']:.1g}"
                      + ("" if u["nan_set_equals_official_omissions"] else ", NaN set DIFFERS"))
        reg = r.get("registration")
        if isinstance(reg, dict):
            ev.append(f"image offset {reg['max_offset_px']:.1f} px")
        if r.get("spot_slide"):
            ss = r["spot_slide"]
            ev.append(f"grid from the {ss['type']} slide table" + (" (held-out sample)" if ss["held_out"]
                                                                   else " (built from this sample)"))
        exact = (isinstance(b, dict) and b.get("set_equal") and isinstance(m, dict)
                 and m["differing_entries"] == 0
                 and (not isinstance(p, dict) or max(p["max_abs_dx_px"], p["max_abs_dy_px"]) == 0)
                 and (not isinstance(cl, dict) or all(isinstance(v, dict) and v.get("labels_identical")
                                                       for v in cl.values()))
                 and (not isinstance(u, dict) or u["nan_set_equals_official_omissions"]))
        if out["status"] is None:
            out["status"] = "validated" if exact else "reads; differences found"
    return out


def main(argv):
    if "--render" in argv:
        with open(os.path.join(C.RESULTS, "tableS1.json")) as f:
            results = json.load(f)
        for r in results:
            if "error" not in r:
                r["summary"] = summarize(r)
        C.write_json(results, "tableS1.json")
        render(results)
        return
    keys = set(argv) or None
    results = []
    for e in ENTRIES:
        if keys and e[0] not in keys:
            continue
        if not os.path.exists(C.path(e[4])):
            print(f"skip {e[0]}: {C.path(e[4])} not downloaded")
            continue
        print(f"== {e[0]}", flush=True)
        try:
            r = run_one(e)
        except Exception as ex:
            traceback.print_exc()
            r = {"key": e[0], "data_type": e[1], "sample": e[2], "spaceranger": e[3],
                 "error": f"{type(ex).__name__}: {ex}", "refused_by": []}
        r["summary"] = summarize(r) if "error" not in r else {"status": "error", "evidence": [r["error"]]}
        print(f"   {r['summary']['status']}: {'; '.join(r['summary']['evidence'])}", flush=True)
        results.append(r)
    if keys:
        # Re-running some samples: keep the others' results, in table order.
        old = os.path.join(C.RESULTS, "tableS1.json")
        prev = {r["key"]: r for r in json.load(open(old))} if os.path.exists(old) else {}
        prev.update({r["key"]: r for r in results})
        results = [prev[e[0]] for e in ENTRIES if e[0] in prev]
    for r in results:  # every row's evidence text from the current code
        if "error" not in r:
            r["summary"] = summarize(r)
    C.write_json(results, "tableS1.json")
    render(results)


def render(results):
    """Write tableS1.tsv and tableS1.md from the per-sample results."""
    hdr = ["Data type", "Public sample", "Space Ranger Version", "Source", "Default behavior",
           "Evidence vs official output"]
    rows, md_rows = [], []
    for r in results:
        sid, url = SOURCES[r["key"]]
        cells = [r["data_type"], r["sample"], r["spaceranger"], None, r["summary"]["status"],
                 "; ".join(r["summary"]["evidence"]) or "—"]
        rows.append(cells[:3] + [f"{sid} {url}"] + cells[4:])
        md_rows.append([_md_cell(c) for c in cells[:3]] + [f"[{sid}]({url})"]
                       + [_md_cell(c) for c in cells[4:]])
    import csv
    with open(os.path.join(C.RESULTS, "tableS1.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(hdr)
        w.writerows(rows)
    md = ["**Supplementary Table S1.** Support matrix: public 10x Genomics .cloupe files read with "
          "cloupe_extract's default checks, and concordance with Space Ranger's own output for the "
          "same run (measured with the checks off, so refused files are characterized too).", "",
          "| " + " | ".join(hdr) + " |", "|" + "---|" * len(hdr)]
    md += ["| " + " | ".join(x) + " |" for x in md_rows]
    md += ["", "Source: the 10x Genomics dataset (ID and page); all are licensed CC BY 4.0. "
           "Concordance is measured with both checks off, so a refused file would still be "
           "characterized. 55 µm spot barcodes do not encode their grid position, but each slide type "
           "has one fixed barcode → grid layout. cloupe_extract reads it from a table built from ONE "
           "public sample of that type (Visium v1: V1_Adult_Mouse_Brain; CytAssist 6.5 mm V4: "
           "CytAssist_FFPE_Human_Breast_Cancer; CytAssist 11 mm V5: CytAssist_11mm_FFPE_Human_Kidney); "
           "the other sample of each type is held out and "
           "validates the table. Image offset: max phase-correlation offset against "
           "`tissue_hires_image.png` (3 × 3 patches), in full-resolution pixels."]
    with open(os.path.join(C.RESULTS, "tableS1.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main(sys.argv[1:])
