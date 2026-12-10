"""Render Table 2 from results/table2_raw.tsv (written by table2_benchmark.sh).

    python paper/table2_render.py     -> results/table2.md, results/table2.tsv

Per (sample, reader): the bytes of the input files the reader needs, and the
median over runs of the load time (the reader call alone, measured inside the
process), the process wall time (including starting R/Python and loading
packages), and the process's peak memory footprint (macOS; max RSS
elsewhere).
"""
import csv
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

READERS = [  # (case, front end, call, what it returns)
    ("loupe2r", "R", "Loupe2R `cloupe_to_seurat()`", "counts, positions, image, analysis{poly}"),
    ("loupe2r_noimage", "R", "Loupe2R `cloupe_to_seurat(include_image = FALSE)`", "counts, positions, analysis{poly}"),
    ("seurat_load10x", "R", "Seurat `Load10X_Spatial({lsize})`", "counts, positions, image{poly}"),
    ("seurat_h5", "R", "Seurat `Read10X_h5()` + `CreateSeuratObject()`", "counts only"),
    ("loupe2py", "Python", "loupe2py `cloupe_to_anndata()`", "counts, positions, image, analysis"),
    ("loupe2py_noimage", "Python", "loupe2py `cloupe_to_anndata(include_image=False)`", "counts, positions, analysis"),
    ("loupe2py_spatialdata", "Python", "loupe2py `cloupe_to_spatialdata()`", "counts, positions, image, analysis{poly}"),
    ("scanpy_h5", "Python", "scanpy `read_10x_h5()`{plus}", "counts{pos}"),
    ("spatialdata_io", "Python", "spatialdata-io `visium_hd({sdio})`", "counts, positions, image{poly}"),
]

OURS = ".cloupe (ours)"
STANDARD = "Space Ranger files"

# Space Ranger bundles as 10x distributes them, for context.
BUNDLES = {
    "crc": ("binned_outputs.tar.gz (2, 8 and 16 µm bins)", 15_912_158_814),
    "kidney": ("segmented_outputs.tar.gz", 3_907_784_171),
}


def input_files(case, s):
    sp = s["spatial"]
    fs = os.path.join(s["outs"], f"{s['dataset_id']}_feature_slice.h5")
    shape = [s["positions"]] if s["positions"] else [s["geojson"]]
    if case.startswith("loupe2"):
        return [s["cloupe"]]
    if case == "seurat_load10x":
        return [s["matrix"], *shape, f"{sp}/scalefactors_json.json", f"{sp}/tissue_lowres_image.png"]
    if case == "seurat_h5":
        return [s["matrix"]]
    if case == "scanpy_h5":
        return [s["matrix"]] + ([s["positions"]] if s["positions"] else [])
    if case == "spatialdata_io":
        return [fs, s["matrix"], *shape, f"{sp}/scalefactors_json.json",
                f"{sp}/tissue_hires_image.png", f"{sp}/tissue_lowres_image.png"]
    raise KeyError(case)


def gb(b):
    return f"{b / 1e9:.2f}"


def main():
    raw = pd.read_csv(os.path.join(C.RESULTS, "table2_raw.tsv"), sep="\t")
    ok = raw[raw["status"] == 0]
    failed = raw[raw["status"] != 0]
    med = ok.groupby(["sample", "case"]).agg(
        load_s=("load_s", "median"), wall_s=("wall_s", "median"),
        peak=("peak_footprint_bytes", "median"), rss=("max_rss_bytes", "median"),
        runs=("rep", "count"), n_obs=("n_obs", "first"))
    rows = []
    for key in [k for k in C.SAMPLES if k in set(raw["sample"])]:
        s = C.SAMPLES[key]
        cells = s["positions"] is None
        for case, lang, call, what in READERS:
            src = OURS if case.startswith("loupe2") else STANDARD
            if (key, case) not in med.index:
                if ((failed["sample"] == key) & (failed["case"] == case)).any():
                    rows.append([s["title"], lang, src, call, "", "", "failed", "", "", "", ""])
                continue
            m = med.loc[(key, case)]
            files = input_files(case, s)
            size = sum(os.path.getsize(C.path(f)) for f in files)
            call_f = call.format(lsize='bin.size = "polygons"' if cells else "bin.size = 8",
                                 sdio="load_segmentations_only=True" if cells else "bin_size=8",
                                 plus="" if cells else " + positions")
            what_f = what.format(poly=", polygons" if cells else "",
                                 pos="" if cells else ", positions")
            peak = m["peak"] if pd.notna(m["peak"]) else m["rss"]
            rows.append([f"{s['title']} ({s['mode'].replace(' um', ' µm')})", lang, src, call_f, what_f,
                         len(files), gb(size), f"{m['load_s']:.1f}", f"{m['wall_s']:.1f}", gb(peak), int(m["runs"])])
    hdr = ["Sample", "Language", "Input", "Reader", "Returns", "Files read", "Input (GB)", "Load (s)", "Process wall (s)",
           "Peak memory (GB)", "Runs"]
    with open(os.path.join(C.RESULTS, "table2.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(hdr)
        w.writerows(rows)
    machine = open(os.path.join(C.RESULTS, "table2_machine.txt")).read().strip().splitlines()
    lines = ["**Table 2.** Input size, load time and peak memory: Loupe2R/Loupe2Py reading a "
             ".cloupe file vs. standard readers of the Space Ranger output for the same run.", "",
             "| " + " | ".join(hdr[:-1]) + " |", "|" + "---|" * (len(hdr) - 1)]
    last = None
    for r in rows:
        samp = r[0] if r[0] != last else ""
        last = r[0]
        lines.append("| " + " | ".join([samp] + [str(x) for x in r[1:-1]]) + " |")
    lines += ["", f"Input: \"{OURS}\" rows test Loupe2R/Loupe2Py, which read the single .cloupe "
              f"file; \"{STANDARD}\" rows are standard readers of Space Ranger's output files for the "
              "same run, shown for comparison. Files read and Input (GB): the files each reader opens, and their total size "
              "(for spatialdata-io this includes `" + "*_feature_slice.h5`, which it requires). "
              "For context, 10x distributes the Space Ranger output as "
              + "; ".join(f"{C.SAMPLES[k]['title']}: {v[0]}, {gb(v[1])} GB"
                          for k, v in BUNDLES.items() if k in set(raw["sample"])) + ". "
              "Load: the reader call alone, timed inside the process. Process wall: the whole "
              "process, including starting R or Python and loading packages. Peak memory: the "
              "process's peak memory footprint from `/usr/bin/time -l`. All values are medians of "
              f"{int(med['runs'].max())} runs, interleaved across readers, with a warm file cache. "
              "squidpy's `read.visium()` is not included because it cannot read Visium HD's "
              "`tissue_positions.parquet`.",
              "", "Machine: " + "; ".join(machine)]
    if len(failed):
        lines += ["", f"Failed runs: {len(failed)} (see table2_raw.tsv)."]
    md = "\n".join(lines) + "\n"
    with open(os.path.join(C.RESULTS, "table2.md"), "w") as f:
        f.write(md)
    print(md)


if __name__ == "__main__":
    main()
