"""Figure 3, dumbbell version: the same comparisons as figure3.py, one row per
(sample, language, with/without image), our reader and the standard reader
as two dots joined by a line on a log axis, so the line's length is the fold
difference and which end is blue shows which reader wins.

    python paper/figure3_dumbbell.py            -> figures/figure3_dumbbell.png, .pdf
    python paper/figure3_dumbbell.py --linear   -> figures/figure3_dumbbell_linear.png, .pdf

Reads results/table2_raw.tsv (medians over runs); pairs as in figure3.py.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from figure3 import INK, INK2, GRID, OURS, PAIRS, SAMPLE_LABELS, STANDARD, medians  # noqa: E402

LINE = "#cfcfcf"
METRICS = [("load_s", "Load time (s, log scale)", (1.5, 60), (2, 5, 10, 20, 50)),
           ("mem_gb", "Peak memory (GB, log scale)", (0.7, 20), (1, 2, 5, 10))]
METRICS_LINEAR = [("load_s", "Load time (s)", (0, 38), (0, 10, 20, 30)),
                  ("mem_gb", "Peak memory (GB)", (0, 12), (0, 2, 4, 6, 8, 10))]
LINEAR = "--linear" in sys.argv


def layout(samples):
    """Rows top to bottom: (y, sample, pair) and headers (y, text, level)."""
    rows, headers, y = [], [], 0.0
    for key in samples:
        headers.append((y, SAMPLE_LABELS[key], 0))
        y += 0.9
        prev = None
        for pair in PAIRS:
            lang = pair[0]
            if lang != prev:
                if prev is not None:
                    y += 0.25
                prev = lang
            rows.append((y, key, pair))
            y += 1.0
        y += 0.5
    return rows, headers, y


def panel(ax, med, rows, col, xlabel, xlim, ticks):
    for y, key, (_, _, ours, std) in rows:
        if (key, ours) not in med.index or (key, std) not in med.index:
            continue
        a, b = med.loc[(key, ours), col], med.loc[(key, std), col]
        ax.plot([a, b], [y, y], color=LINE, lw=2.5, solid_capstyle="round", zorder=1)
        for v, color, z in ((b, STANDARD, 2), (a, OURS, 3)):
            ax.scatter(v, y, s=46, color=color, edgecolor="white", linewidth=1.2, zorder=z)
        lo, hi = (a, b) if a <= b else (b, a)
        fmt = "{:.2f}" if max(a, b) < 3 and col == "mem_gb" else "{:.1f}"
        if LINEAR:
            pad = xlim[1] * 0.022
            lo_x, hi_x = lo - pad, hi + pad
        else:
            lo_x, hi_x = lo / 1.09, hi * 1.09
        ax.text(lo_x, y, fmt.format(lo), ha="right", va="center", fontsize=7, color=INK2)
        ax.text(hi_x, y, fmt.format(hi), ha="left", va="center", fontsize=7, color=INK2)
    if not LINEAR:
        ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlabel, fontsize=8.5, color=INK)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(axis="x", labelsize=7.5, colors=INK2)
    ax.tick_params(axis="y", length=0)


def main():
    med = medians()
    samples = [k for k in C.SAMPLES if k in med.index.get_level_values(0)]
    rows, headers, ymax = layout(samples)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 0.26 * ymax + 0.9), sharey=True,
                             gridspec_kw={"wspace": 0.12})
    for ax, (col, xlabel, xlim, ticks) in zip(axes, METRICS_LINEAR if LINEAR else METRICS):
        panel(ax, med, rows, col, xlabel, xlim, ticks)
    ax = axes[0]
    ax.set_ylim(ymax - 0.3, -0.6)
    ax.set_yticks([y for y, _, _ in rows])
    ax.set_yticklabels([r.replace("\n", " ") for _, _, (_, r, _, _) in rows], fontsize=7.5, color=INK)
    tr = ax.get_yaxis_transform()
    # Language label once per block, left of the row labels.
    seen = set()
    for y, key, (lang, _, _, _) in rows:
        if (key, lang) in seen:
            continue
        seen.add((key, lang))
        ys = [yy for yy, k, p in rows if k == key and p[0] == lang]
        ax.text(-0.33, sum(ys) / len(ys), lang, transform=tr, ha="right", va="center",
                fontsize=8, fontweight="bold", color=INK)
    for y, text, _ in headers:
        ax.text(-0.62, y, text, transform=tr, ha="left", va="center", fontsize=9,
                fontweight="bold", color=INK)
    for ax, letter in zip(axes, "ab"):
        ax.text(0, 1.0, letter, transform=ax.transAxes, fontsize=11, fontweight="bold",
                va="bottom", ha="left")

    handles = [plt.Line2D([], [], marker="o", ls="", markersize=7, color=c, markeredgecolor="white")
               for c in (OURS, STANDARD)]
    fig.legend(handles, ["Loupe2R / Loupe2Py, reading the .cloupe",
                         "Standard reader, reading Space Ranger files"],
               loc="upper center", ncol=2, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, 1.04), handletextpad=0.3)

    os.makedirs(C.FIGURES, exist_ok=True)
    name = "figure3_dumbbell_linear" if LINEAR else "figure3_dumbbell"
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(C.FIGURES, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    print(os.path.join(C.FIGURES, f"{name}.png"))


if __name__ == "__main__":
    main()
