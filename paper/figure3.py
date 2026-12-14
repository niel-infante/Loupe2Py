"""Figure 3: load time and peak memory of Loupe2R/Loupe2Py reading a .cloupe
vs. the standard reader of the Space Ranger output (the Table 2 benchmark as
a figure).

    python paper/figure3.py      -> figures/figure3.png, .pdf

Reads results/table2_raw.tsv (written by table2_benchmark.sh); each bar is the
median over runs. One row of panels per sample (time, peak memory). In each
panel, bars are grouped by language and by whether the tissue image is
loaded; within a group, our reader next to the standard reader returning the
closest thing (PAIRS below). Table 2 has every reader.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

# (language, returns, our case, standard case), left to right.
PAIRS = [
    ("R", "With\nimage", "loupe2r", "seurat_load10x"),
    ("R", "Without\nimage", "loupe2r_noimage", "seurat_h5"),
    ("Python", "With\nimage", "loupe2py_spatialdata", "spatialdata_io"),
    ("Python", "Without\nimage", "loupe2py_noimage", "scanpy_h5"),
]
OURS, STANDARD = "#257de0", "#a3a3a3"     # our readers in the accent; the comparison in neutral gray
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SAMPLE_LABELS = {"crc": "Colorectal cancer (8 µm bins)", "kidney": "Kidney (cell segmentation)"}
METRICS = [("load_s", "Load time (s)"), ("mem_gb", "Peak memory (GB)")]
BAR_W, GAP, LANG_GAP = 0.38, 0.03, 0.45


def medians():
    raw = pd.read_csv(os.path.join(C.RESULTS, "table2_raw.tsv"), sep="\t")
    raw = raw[raw["status"] == 0].copy()
    raw["mem_gb"] = raw["peak_footprint_bytes"].fillna(raw["max_rss_bytes"]) / 1e9
    return raw.groupby(["sample", "case"])[["load_s", "mem_gb"]].median()


def group_x():
    """x centre of each PAIRS group, with extra space between languages."""
    xs, x, prev = [], 0.0, None
    for lang, *_ in PAIRS:
        if prev is not None:
            x += 1.0 + (LANG_GAP if lang != prev else 0.0)
        xs.append(x)
        prev = lang
    return xs


def panel(ax, med, key, col, ylabel):
    xs = group_x()
    vals = [med.loc[(key, c), col] for _, _, o, s in PAIRS for c in (o, s) if (key, c) in med.index]
    vmax = max(vals)
    fmt = "{:.2f}" if vmax < 3 else "{:.1f}"
    for x, (_, _, ours, std) in zip(xs, PAIRS):
        for dx, case, color in ((-1, ours, OURS), (1, std, STANDARD)):
            if (key, case) not in med.index:
                continue
            v = med.loc[(key, case), col]
            bx = x + dx * (BAR_W + GAP) / 2
            ax.bar(bx, v, width=BAR_W, color=color, linewidth=0)
            ax.text(bx, v + vmax * 0.015, fmt.format(v), ha="center", va="bottom", fontsize=7, color=INK2)
    ax.set_xticks(xs)
    ax.set_xticklabels([r for _, r, _, _ in PAIRS], fontsize=7.5, color=INK)
    for lang in dict.fromkeys(p[0] for p in PAIRS):
        gx = [x for x, p in zip(xs, PAIRS) if p[0] == lang]
        ax.text(sum(gx) / len(gx), -0.2, lang, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=8.5, fontweight="bold", color=INK)
    ax.set_ylim(0, vmax * 1.12)
    ax.set_ylabel(ylabel, fontsize=8.5, color=INK)
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(axis="y", labelsize=7.5, colors=INK2, length=0)
    ax.tick_params(axis="x", length=0)


def main():
    med = medians()
    samples = [k for k in C.SAMPLES if k in med.index.get_level_values(0)]
    fig, axes = plt.subplots(len(samples), 2, figsize=(7.2, 2.9 * len(samples)),
                             gridspec_kw={"hspace": 0.75, "wspace": 0.25}, squeeze=False)
    letters = iter("abcdefgh")
    for i, key in enumerate(samples):
        for j, (col, ylabel) in enumerate(METRICS):
            ax = axes[i, j]
            panel(ax, med, key, col, ylabel)
            ax.text(-0.12, 1.06, next(letters), transform=ax.transAxes, fontsize=11,
                    fontweight="bold", va="bottom", ha="left")
        bb0, bb1 = axes[i, 0].get_position(), axes[i, 1].get_position()
        fig.text((bb0.x0 + bb1.x1) / 2, bb0.y1 + 0.045, SAMPLE_LABELS[key], ha="center",
                 va="bottom", fontsize=10, fontweight="bold", color=INK)

    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (OURS, STANDARD)]
    fig.legend(handles, ["Loupe2R / Loupe2Py, reading the .cloupe",
                         "Standard reader, reading Space Ranger files"],
               loc="upper center", ncol=2, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, 1.035), handlelength=1.2)

    os.makedirs(C.FIGURES, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(C.FIGURES, f"figure3.{ext}"), dpi=300, bbox_inches="tight")
    print(os.path.join(C.FIGURES, "figure3.png"))


if __name__ == "__main__":
    main()
