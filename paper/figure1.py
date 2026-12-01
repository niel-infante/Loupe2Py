"""Figure 1: the tissue image and bins recovered from a .cloupe file, against
Space Ranger's own images, from capture-area scale down to single 8 um bins.

    python paper/figure1.py            -> figures/figure1.png, .pdf; results/figure1.json

Top row (capture area, all at the size of Space Ranger's hires image):
  a  Space Ranger's tissue_hires_image.png
  b  the image reconstructed from the .cloupe tile pyramid, at the same size
  c  b with each bin's total counts (log1p) drawn at its recovered position
Bottom row (native resolution, a tissue edge near the right of the capture
area, where the pre-fix tile-stitching drift was largest):
  d  the source microscope image Space Ranger was given (.btf), cropped
  e  the .cloupe reconstruction of the same region
  Both with the outline of every 8 um bin, drawn at the official
  (d, tissue_positions.parquet) and the recovered (e, .cloupe) positions.

The per-bin totals are checked against the official filtered matrix before
anything is drawn; the script stops if a single bin differs. The residual
offset between d and e is measured by phase correlation and written to
results/figure1.json.

Two non-obvious choices, kept from the original script:
- Panels b/c are reconstructed at the official hires image's own size, so a
  and b differ only by what the files hold, not by resolution.
- Bins are drawn at their own pixel coordinates, not on an array_row x
  array_col grid: in Visium HD, array_row runs opposite to pxl_row, and
  imshow on the grid would silently flip the overlay.
"""
import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from registration_check import phase_shift  # noqa: E402

BOX = "#FFD400"
HALO = "#1A1A1A"
BIN_EDGE = "#00E5FF"


def halo(lw):
    return [pe.withStroke(linewidth=lw + 1.8, foreground=HALO)]


def scale_bar(ax, px_per_um, um, label, loc=(0.05, 0.06), color="white"):
    """Horizontal scale bar of `um` microns, in axes-fraction position."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()           # imshow: y0 > y1
    w = um * px_per_um
    x = x0 + loc[0] * (x1 - x0)
    y = y0 + loc[1] * (y1 - y0)
    ax.plot([x, x + w], [y, y], color=color, lw=3, solid_capstyle="butt",
            path_effects=halo(3))
    ax.text(x + w / 2, y + 0.02 * (y1 - y0), label, color=color, ha="center", va="bottom",
            fontsize=9, fontweight="bold", path_effects=halo(1.2))


def panel_label(ax, s):
    ax.text(-0.01, 1.01, s, transform=ax.transAxes, fontsize=14, fontweight="bold",
            va="bottom", ha="right")


def clean(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def per_bin_totals(d, h5):
    """Total counts per barcode, verified against the official matrix."""
    tot = np.asarray(d.counts.sum(axis=0), dtype=np.int64).ravel()
    M, obc, _, _, _ = C.read_official_matrix(h5)
    otot = np.asarray(M.sum(axis=0)).ravel()
    oi = {b: i for i, b in enumerate(obc)}
    aligned = otot[[oi[b] for b in d.barcodes]]
    n_diff = int((aligned != tot).sum())
    if n_diff:
        raise SystemExit(f"{n_diff} bins' totals differ from the official matrix; not drawing")
    return tot


def choose_inset(d, win_bins, right_frac=0.15):
    """A tissue edge near the right of the capture area: an edge bin (present,
    with an absent 4-neighbour) in the right `right_frac` of the bins' x range
    whose surrounding window is closest to half tissue. Deterministic."""
    from scipy.ndimage import uniform_filter
    ar, ac = d.array_row.astype(int), d.array_col.astype(int)
    P = np.zeros((ar.max() + 1, ac.max() + 1), bool)
    P[ar, ac] = True
    pad = np.pad(P, 1)
    edge = P & (~pad[:-2, 1:-1] | ~pad[2:, 1:-1] | ~pad[1:-1, :-2] | ~pad[1:-1, 2:])
    frac = uniform_filter(P.astype(float), size=(win_bins[1], win_bins[0]), mode="constant")
    px = d.pxl_col
    lo = np.nanmax(px) - right_frac * (np.nanmax(px) - np.nanmin(px))
    cand = np.where(edge[ar, ac] & (px >= lo))[0]
    score = np.abs(frac[ar[cand], ac[cand]] - 0.5) - 1e-9 * px[cand]
    k = cand[np.argmin(score)]
    return float(d.pxl_col[k]), float(d.pxl_row[k])


def bin_outlines(ax, xs, ys, side, x0, y0, lw=0.6):
    rects = [Rectangle((x - x0 - side / 2, y - y0 - side / 2), side, side) for x, y in zip(xs, ys)]
    ax.add_collection(PatchCollection(rects, facecolor="none", edgecolor=BIN_EDGE, linewidth=lw))


def build(outdir, dpi):
    from cloupe_extract import read_cloupe
    from cloupe_extract._vendor.cloupe import Cloupe
    from cloupe_extract.extract import stitch_image
    s = C.SAMPLES["crc"]
    C.require(s["cloupe"], s["matrix"], s["positions"], s["spatial"], s["source_image"])
    cloupe = C.path(s["cloupe"])
    sp = C.path(s["spatial"])
    sf = json.load(open(os.path.join(sp, "scalefactors_json.json")))
    mpp = sf["microns_per_pixel"]
    spot = sf["spot_diameter_fullres"]

    print("reading the .cloupe (counts and positions) ...", flush=True)
    d = read_cloupe(cloupe, include_image=False, verbose=False)
    tot = per_bin_totals(d, C.path(s["matrix"]))
    print(f"  {len(tot):,} bins; per-bin totals identical to the official matrix", flush=True)

    official = Image.open(os.path.join(sp, "tissue_hires_image.png")).convert("RGB")
    cl = Cloupe(cloupe, load_csr=False)
    W, H = cl.index_block["SpatialImageTiles"][0]["Dims"]
    print(f"reconstructing at the hires size {official.size} ...", flush=True)
    rec = stitch_image(cl, target_size=official.size).convert("RGB")
    sx, sy = official.size[0] / W, official.size[1] / H

    # Capture-area crop (hires px).
    px, py = d.pxl_col * sx, d.pxl_row * sy
    half = spot * sx / 2
    bx0, bx1, by0, by1 = np.nanmin(px) - half, np.nanmax(px) + half, np.nanmin(py) - half, np.nanmax(py) + half
    m = 0.02 * (bx1 - bx0)
    cx0, cx1 = int(max(0, bx0 - m)), int(min(official.size[0], bx1 + m))
    cy0, cy1 = int(max(0, by0 - m)), int(min(official.size[1], by1 + m))
    a_img = np.asarray(official.crop((cx0, cy0, cx1, cy1)))
    b_img = np.asarray(rec.crop((cx0, cy0, cx1, cy1)))
    h, w = a_img.shape[:2]

    # Count overlay rasterised in pixel space (see module docstring).
    overlay = np.full((h, w), np.nan)
    vals = np.log1p(tot)
    xi, yi = np.round(px - cx0).astype(int), np.round(py - cy0).astype(int)
    reach = int(np.ceil(spot * sx / 2))
    for dy in range(-reach, reach + 1):
        for dx in range(-reach, reach + 1):
            xx, yy = xi + dx, yi + dy
            ok = (xx >= 0) & (xx < w) & (yy >= 0) & (yy < h)
            overlay[yy[ok], xx[ok]] = vals[ok]

    # Inset at native resolution.
    win_bins = (20, 14)
    icx, icy = choose_inset(d, win_bins)
    iw, ih = win_bins[0] * spot, win_bins[1] * spot
    ix0, iy0 = int(round(icx - iw / 2)), int(round(icy - ih / 2))
    ix1, iy1 = ix0 + int(round(iw)), iy0 + int(round(ih))
    print(f"inset: native ({ix0},{iy0})-({ix1},{iy1}), {ix1 - ix0}x{iy1 - iy0} px", flush=True)
    import tifffile
    import zarr
    z = zarr.open(tifffile.imread(C.path(s["source_image"]), aszarr=True), mode="r")
    if tuple(z.shape[:2]) != (H, W):
        raise SystemExit(f"source image is {z.shape[:2]}, .cloupe native is {(H, W)}")
    d_img = np.asarray(z[iy0:iy1, ix0:ix1])[..., :3]
    e_img = np.asarray(stitch_image(cl, region=(ix0, iy0, ix1, iy1)).convert("RGB"))
    inset_max_pixel_diff = int(np.abs(d_img.astype(int) - e_img.astype(int)).max())
    print(f"  inset max |pixel difference| source vs reconstruction: {inset_max_pixel_diff}", flush=True)
    dyy, dxx, _ = phase_shift(d_img.mean(axis=2).astype(float), e_img.mean(axis=2).astype(float))
    inset_offset = float(np.hypot(dxx, dyy))
    print(f"  inset offset (phase correlation): dx={dxx:.2f} dy={dyy:.2f} px "
          f"= {inset_offset * mpp:.2f} um", flush=True)

    pos = pd.read_parquet(C.path(s["positions"])).set_index("barcode")
    pos = pos[pos["in_tissue"] == 1]       # the filtered bins, as in the .cloupe
    inside = lambda x, y: (x > ix0 - spot) & (x < ix1 + spot) & (y > iy0 - spot) & (y < iy1 + spot)
    po = pos[inside(pos["pxl_col_in_fullres"], pos["pxl_row_in_fullres"])]
    sel = inside(d.pxl_col, d.pxl_row)

    # ---- layout
    top_aspect = w / h
    fig_w = 11.0
    top_h = (fig_w / 3) / top_aspect
    bot_w = fig_w * 0.40
    bot_h = bot_w * (iy1 - iy0) / (ix1 - ix0)
    fig = plt.figure(figsize=(fig_w, top_h + bot_h + 1.3))
    gs = fig.add_gridspec(2, 6, height_ratios=[top_h, bot_h], hspace=0.22, wspace=0.06,
                          left=0.03, right=0.93, top=0.95, bottom=0.03)
    axa, axb, axc = fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6])
    axd, axe = fig.add_subplot(gs[1, 0:3]), fig.add_subplot(gs[1, 3:6])

    axa.imshow(a_img)
    axb.imshow(b_img)
    axc.imshow(b_img)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(alpha=0.0)
    im = axc.imshow(np.ma.masked_invalid(overlay), cmap=cmap, alpha=0.85, interpolation="nearest")
    titles = [("a", "Space Ranger: tissue_hires_image.png"),
              ("b", "Reconstructed from cloupe_008um.cloupe"),
              ("c", "b + total counts per 8 µm bin")]
    hires_px_per_um = sx / mpp
    for ax, (lab, t) in zip((axa, axb, axc), titles):
        clean(ax)
        ax.set_title(t, fontsize=10)
        panel_label(ax, lab)
        scale_bar(ax, hires_px_per_um, 1000, "1 mm")
    for ax in (axa, axb):
        r = Rectangle(((ix0 * sx) - cx0, (iy0 * sy) - cy0), (ix1 - ix0) * sx, (iy1 - iy0) * sy,
                      fill=False, edgecolor=BOX, linewidth=1.8)
        r.set_path_effects(halo(1.8))
        ax.add_patch(r)
        ax.annotate("d, e", xy=((ix0 * sx) - cx0, (iy0 * sy) - cy0), xytext=(-30, 12),
                    textcoords="offset points", color=BOX, fontsize=9, fontweight="bold",
                    path_effects=halo(1.2), arrowprops=dict(arrowstyle="-", color=BOX, lw=1.2))
    cax = fig.add_axes([0.935, 0.60, 0.01, 0.30])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("log1p(total counts)", fontsize=9)
    cb.ax.tick_params(labelsize=8)

    axd.imshow(d_img, interpolation="nearest")
    bin_outlines(axd, po["pxl_col_in_fullres"].to_numpy(), po["pxl_row_in_fullres"].to_numpy(), spot, ix0, iy0)
    axe.imshow(e_img, interpolation="nearest")
    bin_outlines(axe, d.pxl_col[sel], d.pxl_row[sel], spot, ix0, iy0)
    for ax, (lab, t) in zip((axd, axe), [
            ("d", "Source image given to Space Ranger (.btf), native resolution;\n"
                  "bins at tissue_positions.parquet"),
            ("e", "Reconstructed from the .cloupe, native resolution"
                  + (" (pixel-identical to d)" if inset_max_pixel_diff == 0 else "")
                  + ";\nbins at the positions recovered from the .cloupe")]):
        ax.set_xlim(-0.5, (ix1 - ix0) - 0.5)
        ax.set_ylim((iy1 - iy0) - 0.5, -0.5)
        clean(ax)
        ax.set_title(t, fontsize=9.5)
        panel_label(ax, lab)
        scale_bar(ax, 1 / mpp, 50, "50 µm")

    os.makedirs(outdir, exist_ok=True)
    base = os.path.join(outdir, "figure1")
    fig.savefig(base + ".png", dpi=dpi)
    fig.savefig(base + ".pdf", dpi=dpi)
    print(f"saved {base}.png and .pdf", flush=True)
    C.write_json({
        "cloupe": os.path.basename(cloupe), "hires_size": list(official.size), "native_size": [W, H],
        "capture_crop_hires_px": [cx0, cy0, cx1, cy1],
        "inset_native_px": [ix0, iy0, ix1, iy1], "inset_bins": list(win_bins),
        "inset_max_pixel_diff": inset_max_pixel_diff,
        "inset_offset_px": {"dx": float(dxx), "dy": float(dyy), "abs": inset_offset,
                            "abs_um": inset_offset * mpp},
        "bins_drawn_official": int(len(po)), "bins_drawn_cloupe": int(sel.sum()),
        "per_bin_totals_identical": True, "n_bins": int(len(tot)),
    }, "figure1.json")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default=C.FIGURES)
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args()
    build(a.outdir, a.dpi)


if __name__ == "__main__":
    main()
