"""Figure 2: what resolution the tissue image comes back at, and what that costs.

    python paper/figure2.py [--um-per-px 2] [--zoom-center X Y]
        -> figures/figure2.png, .pdf; results/figure2.json

Three columns at three zoom levels, the same regions in each:
  native      the .cloupe image at full resolution (0.27 um per pixel on
              CRC): what cloupe_to_spatialdata() exposes as its full-resolution
              pyramid level, and pixel-identical to the source image
              (image_identity.py)
  default     the image cloupe_to_anndata()/cloupe_to_seurat() embed by
              default, downsampled to um_per_px = 2
  Space Ranger  tissue_hires_image.png (3.4 um per pixel on CRC), what Space Ranger's
              own outs/ give a Seurat/scanpy user
Panels are drawn with nearest-neighbour interpolation, so each shows the
pixels it actually has.

Native crops are reconstructed with stitch_image(region=...), decoding only
the tiles they touch; the 3.7-gigapixel native image is never assembled. The
zoom region is the most textured block inside the tissue (highest local
variance on the downsampled image) unless --zoom-center is given, in
downsampled-image pixels.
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
from matplotlib.patches import Rectangle
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

BOX, HALO, LW = "#FFD400", "#1A1A1A", 2.0
ROW_FRACS = (None, 0.16, 0.035)          # zoom width as a fraction of the tissue bbox width
ROW_LABELS = ("Capture area", "Zoom", "Zoom further")
OVERVIEW_PX = 1600                       # row 1 is an at-a-glance view in every column


def find_zoom_center(arr, area, block=24):
    """Most textured block (highest local grey-level s.d.) that lies wholly
    on tissue inside `area` (x0, y0, x1, y1) of `arr`, kept 3 blocks from
    the area's edges."""
    gray = arr.mean(axis=2)
    tissue = gray < 220
    x0, y0, x1, y1 = (int(v) for v in area)
    margin = block * 3
    best = (-1.0, None, None)
    for by in range(y0 + margin, y1 - margin, block):
        for bx in range(x0 + margin, x1 - margin, block):
            if not tissue[by:by + block, bx:bx + block].all():
                continue
            sc = float(gray[by:by + block, bx:bx + block].std())
            if sc > best[0]:
                best = (sc, bx + block // 2, by + block // 2)
    if best[1] is None:
        raise SystemExit("no structured region to zoom into")
    return best[1], best[2]


def nice_length(width_um, frac=0.18):
    """A round scale-bar length near `frac` of the panel width."""
    target = frac * width_um
    return min((20, 50, 100, 200, 500, 1000, 2000, 5000), key=lambda v: abs(np.log(v / target)))


def box_rect(outer, inner, scale):
    r = Rectangle(((inner[0] - outer[0]) * scale, (inner[1] - outer[1]) * scale),
                  (inner[2] - inner[0]) * scale, (inner[3] - inner[1]) * scale,
                  fill=False, edgecolor=BOX, linewidth=LW)
    r.set_path_effects([pe.withStroke(linewidth=LW + 1.8, foreground=HALO)])
    return r


def scale_bar(ax, px_per_um, um, label):
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    w = um * px_per_um
    x, y = x0 + 0.06 * (x1 - x0), y0 + 0.07 * (y1 - y0)
    halo = [pe.withStroke(linewidth=4.5, foreground=HALO)]
    ax.plot([x, x + w], [y, y], color="white", lw=3, solid_capstyle="butt", path_effects=halo)
    ax.text(x + w / 2, y + 0.03 * (y1 - y0), label, color="white", ha="center", va="bottom",
            fontsize=8, fontweight="bold",
            path_effects=[pe.withStroke(linewidth=2.2, foreground=HALO)])


def build(outdir, um_per_px, dpi, zoom_center):
    from cloupe_extract._vendor.cloupe import Cloupe
    from cloupe_extract.extract import (_mpp_from_index, _spot_diam_from_spatial,
                                        get_spatial_projection, stitch_image, target_image_size)
    import logging
    logging.disable(logging.CRITICAL)
    s = C.SAMPLES["crc"]
    C.require(s["cloupe"], s["spatial"])
    sp = C.path(s["spatial"])
    sf = json.load(open(os.path.join(sp, "scalefactors_json.json")))
    mpp = sf["microns_per_pixel"]
    cl = Cloupe(C.path(s["cloupe"]), load_csr=False)
    W, H = cl.index_block["SpatialImageTiles"][0]["Dims"]
    spot = _spot_diam_from_spatial(get_spatial_projection(cl))
    small_size = target_image_size((W, H), _mpp_from_index(cl), um_per_px)
    print(f"native {W}x{H} ({mpp:.3f} um/px); um_per_px={um_per_px} -> {small_size}", flush=True)
    small = stitch_image(cl, target_size=small_size).convert("RGB")
    sr = Image.open(os.path.join(sp, "tissue_hires_image.png")).convert("RGB")

    sw = small.size[0] / W                 # scale native -> each column's pixels
    srw = sr.size[0] / W
    small_arr = np.asarray(small)
    # Row 1 frames the capture area (bins' extent, as in Figure 1); rows 2-3
    # zoom into the most textured tissue inside it.
    spj = get_spatial_projection(cl)
    pc, pr = np.asarray(spj["pxl_col"], float), np.asarray(spj["pxl_row"], float)
    m = 0.02 * (np.nanmax(pc) - np.nanmin(pc))
    cap = (max(0, np.nanmin(pc) - spot / 2 - m), max(0, np.nanmin(pr) - spot / 2 - m),
           min(W, np.nanmax(pc) + spot / 2 + m), min(H, np.nanmax(pr) + spot / 2 + m))
    if zoom_center is None:
        cx, cy = find_zoom_center(small_arr, [v * sw for v in cap])
    else:
        cx, cy = zoom_center
    bx0, by0, bx1, by1 = cap
    ncx, ncy = cx / sw, cy / sw
    aspect = (bx1 - bx0) / (by1 - by0)
    boxes = [cap]
    for f in ROW_FRACS[1:]:
        # Centred on the zoom point, shifted (not shrunk) to lie inside the box above.
        o = boxes[-1]
        w = f * (bx1 - bx0)
        h = w / aspect
        x0 = min(max(ncx - w / 2, o[0]), o[2] - w)
        y0 = min(max(ncy - h / 2, o[1]), o[3] - h)
        boxes.append((x0, y0, x0 + w, y0 + h))
    boxes = [tuple(int(round(v)) for v in b) for b in boxes]
    print("regions (native px):", boxes, flush=True)

    def crop(img, scale, b):
        return img.crop(tuple(int(round(v * scale)) for v in b))

    panels = []    # rows x cols of (array, scale native->panel px)
    for r, b in enumerate(boxes):
        row = []
        if r == 0:
            nat = stitch_image(cl, region=b, target_size=(OVERVIEW_PX, int(OVERVIEW_PX * (b[3] - b[1]) / (b[2] - b[0])))).convert("RGB")
            row.append((np.asarray(nat), nat.size[0] / (b[2] - b[0])))
        else:
            nat = stitch_image(cl, region=b).convert("RGB")
            row.append((np.asarray(nat), 1.0))
        for img, scale in ((small, sw), (sr, srw)):
            c = crop(img, scale, b)
            row.append((np.asarray(c), c.size[0] / (b[2] - b[0])))
        panels.append(row)

    um_px = [mpp, mpp / sw, mpp / srw]
    bin_um = 8.0                           # CRC: Space Ranger's binned .cloupe is 8 um bins
    cols = [f"Native (.cloupe)\n{um_px[0]:.2f} µm/px · {bin_um / um_px[0]:.1f} px per 8 µm bin",
            f"Default, um_per_px = {um_per_px:g}\n{um_px[1]:.1f} µm/px · {bin_um / um_px[1]:.1f} px per 8 µm bin",
            f"Space Ranger tissue_hires_image.png\n{um_px[2]:.1f} µm/px · {bin_um / um_px[2]:.1f} px per 8 µm bin"]
    panel_w = 3.55
    fig, axes = plt.subplots(3, 3, figsize=(3 * panel_w + 0.5, 3 * panel_w / aspect + 1.1))
    for r in range(3):
        for c in range(3):
            ax = axes[r, c]
            arr, scale = panels[r][c]
            ax.imshow(arr, interpolation="nearest" if r else "antialiased")
            ax.set_autoscale_on(False)
            ax.set_xticks([]); ax.set_yticks([])
            for spn in ax.spines.values():
                spn.set_visible(False)
            if r == 0:
                ax.set_title(cols[c], fontsize=10.5, fontweight="bold")
            if r + 1 < 3:
                ax.add_patch(box_rect(boxes[r], boxes[r + 1], scale))
            um = nice_length((boxes[r][2] - boxes[r][0]) * mpp)
            scale_bar(ax, scale / mpp, um, f"{um // 1000} mm" if um >= 1000 else f"{um} µm")
            if r > 0:
                h, w = arr.shape[:2]
                ax.text(0.98, 0.03, f"{w}×{h} px", transform=ax.transAxes, ha="right", va="bottom",
                        fontsize=7.5, color="white",
                        path_effects=[pe.withStroke(linewidth=2, foreground=HALO)])
        axes[r, 0].set_ylabel(ROW_LABELS[r], fontsize=11)
    fig.tight_layout(rect=[0.01, 0.01, 0.99, 0.99], h_pad=0.6, w_pad=0.4)
    os.makedirs(outdir, exist_ok=True)
    base = os.path.join(outdir, "figure2")
    fig.savefig(base + ".png", dpi=dpi)
    fig.savefig(base + ".pdf", dpi=dpi)
    print(f"saved {base}.png and .pdf", flush=True)
    C.write_json({"native_size": [W, H], "default_size": list(small.size), "sr_hires_size": list(sr.size),
                  "um_per_px": {"native": um_px[0], "default": um_px[1], "spaceranger_hires": um_px[2]},
                  "regions_native_px": boxes, "zoom_center_default_px": [int(cx), int(cy)]}, "figure2.json")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default=C.FIGURES)
    ap.add_argument("--um-per-px", type=float, default=2.0)
    ap.add_argument("--zoom-center", type=int, nargs=2, metavar=("X", "Y"))
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args()
    build(a.outdir, a.um_per_px, a.dpi, a.zoom_center)


if __name__ == "__main__":
    main()
