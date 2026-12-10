"""Render the tissue-image benchmark from results/image_benchmark_raw.tsv
(written by image_benchmark.sh).

    python paper/image_benchmark_render.py   -> results/image_benchmark.md, .tsv

Per (sample, case): output size, median time (the reconstruction alone,
measured inside the process) and median peak memory footprint (macOS; max RSS
elsewhere). The last column is arithmetic, not a measurement: the size of the
same image as R's double-precision array (8 bytes per channel per pixel),
which is what cloupe_to_seurat() hands Seurat.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

CASES = [
    ("default", "Default, 2 µm per pixel"),
    ("region_1mm", "1 mm × 1 mm window, native resolution"),
    ("full", "Whole image, native resolution"),
]


def main():
    raw = pd.read_csv(os.path.join(C.RESULTS, "image_benchmark_raw.tsv"), sep="\t")
    raw = raw[raw["status"] == 0]
    raw["mem"] = raw["peak_footprint_bytes"].fillna(raw["max_rss_bytes"])
    rows = []
    for key in C.SAMPLES:
        for case, label in CASES:
            r = raw[(raw["sample"] == key) & (raw["case"] == case)]
            if r.empty:
                continue
            w, h = int(r["width"].iloc[0]), int(r["height"].iloc[0])
            mpp = float(r["native_um_per_px"].iloc[0])
            # Windows are at native resolution; only "default" is downsampled.
            um_px = mpp * int(r["native_width"].iloc[0]) / w if case == "default" else mpp
            rows.append({
                "Sample": C.SAMPLES[key]["title"],
                "Image": label,
                "Pixels": f"{w:,} × {h:,} ({w * h / 1e9:.2f} Gpx)" if w * h >= 1e8 else f"{w:,} × {h:,}",
                "µm per pixel": f"{um_px:.2f}",
                "Time (s)": f"{r['load_s'].median():.1f}",
                "Peak memory (GB)": f"{r['mem'].median() / 1e9:.2f}",
                "As R double array (GB)": f"{w * h * 3 * 8 / 1e9:.1f}",
                "Runs": len(r),
            })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(C.RESULTS, "image_benchmark.tsv"), sep="\t", index=False)
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    note = ("Reconstructing the tissue image from the `.cloupe` alone (no count matrix), in Python, "
            "as `read_cloupe()` does. Time is the reconstruction inside the process; peak memory is "
            "the whole process's peak footprint (`/usr/bin/time -l`). The last column is computed, "
            "not measured: the same image as an R double-precision array, as `cloupe_to_seurat()` "
            "passes it to Seurat.")
    with open(os.path.join(C.RESULTS, "image_benchmark.md"), "w") as f:
        f.write("\n".join(lines) + "\n\n" + note + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
