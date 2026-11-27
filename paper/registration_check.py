"""Image registration check: .cloupe reconstruction vs. official Space Ranger hires image.

Reconstructs the tissue image from a .cloupe file at the official
tissue_hires_image.png's own dimensions, then measures the residual shift
between the two by phase correlation on a 3x3 grid of patches spanning the
capture area (10th-90th percentile of bin positions), reported in native
full-resolution pixels and microns. Also reports the global Pearson r.

Usage:
  python registration_check.py <cloupe> <square_008um dir> [old_pkg_dir]

old_pkg_dir (optional) is a copy of a previous cloupe_extract package,
renamed to the importable name `cloupe_extract_old`, to compare the pre-fix
stitching against the current one (used for the response-letter numbers).

Results on the public CRC sample (2026-11-27, cloupe_extract 0.4.0 vs fix):
  0.4.0 (511 px tile stride): r = 0.7952, max offset 115.7 px (31.7 um)
  fixed (Deep Zoom layout):   r = 0.9983, max offset   0.7 px ( 0.2 um)

Roadmap Phase 5 folds this into Table 1.
"""
import importlib, json, logging, os, sys
logging.disable(logging.CRITICAL)
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
from cloupe_extract._vendor.cloupe import Cloupe
from cloupe_extract.extract import stitch_tiles, get_spatial_projection

cloupe_path, sq = sys.argv[1], sys.argv[2]
old_src = sys.argv[3] if len(sys.argv) > 3 else None
official = Image.open(os.path.join(sq, "spatial", "tissue_hires_image.png")).convert("L")
sf = json.load(open(os.path.join(sq, "spatial", "scalefactors_json.json")))
cl = Cloupe(cloupe_path, load_csr=False)
ts = cl.index_block["SpatialImageTiles"][0]
W, H = ts["Dims"]
mpp = next(p for p in cl.index_block["Projections"] if p["Name"] == "Spatial")["MicronsPerPixel"]
sp = get_spatial_projection(cl)
pc, pr = np.array(sp["pxl_col"]), np.array(sp["pxl_row"])
s = official.size[0] / W
print(f"official hires {official.size}, scalef(json)={sf['tissue_hires_scalef']:.6f}, size-ratio={s:.6f}")

def phase_shift(a, b):
    """Integer+subpixel (dy, dx) such that b ~= a shifted by (dy, dx)."""
    a = a - a.mean(); b = b - b.mean()
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    F = np.fft.fft2(a * win) * np.conj(np.fft.fft2(b * win))
    r = np.fft.ifft2(F / (np.abs(F) + 1e-9)).real
    iy, ix = np.unravel_index(np.argmax(r), r.shape)
    def sub(c, n, get):
        l, m, h = get((c - 1) % n), get(c), get((c + 1) % n)
        den = l - 2 * m + h
        return c + (0.5 * (l - h) / den if den != 0 else 0)
    dy = sub(iy, r.shape[0], lambda k: r[k, ix]); dx = sub(ix, r.shape[1], lambda k: r[iy, k])
    if dy > r.shape[0] / 2: dy -= r.shape[0]
    if dx > r.shape[1] / 2: dx -= r.shape[1]
    return -dy, -dx

off = np.asarray(official, dtype=float)
# 3x3 grid of patch centres across the capture area (hires px)
xs = np.linspace(np.percentile(pc, 10), np.percentile(pc, 90), 3) * s
ys = np.linspace(np.percentile(pr, 10), np.percentile(pr, 90), 3) * s
P = 192

def evaluate(name, stitch):
    rec = np.asarray(stitch(cl, target_size=official.size).convert("L"), dtype=float)
    r_all = np.corrcoef(rec.ravel(), off.ravel())[0, 1]
    print(f"\n== {name}: global Pearson r vs official hires = {r_all:.4f}")
    worst = 0
    for y in ys:
        for x in xs:
            y0, x0 = int(y - P / 2), int(x - P / 2)
            y0 = max(0, min(y0, off.shape[0] - P)); x0 = max(0, min(x0, off.shape[1] - P))
            dy, dx = phase_shift(off[y0:y0+P, x0:x0+P], rec[y0:y0+P, x0:x0+P])
            nx, ny = dx / s, dy / s  # native px
            worst = max(worst, np.hypot(nx, ny))
            print(f"  patch@native({x/s:7.0f},{y/s:7.0f}): offset dx={nx:7.1f} dy={ny:7.1f} native px "
                  f"({nx*mpp:6.1f}, {ny*mpp:6.1f} um)")
    print(f"  max |offset| = {worst:.1f} native px = {worst*mpp:.1f} um")

evaluate("FIXED (working tree)", stitch_tiles)
if old_src:
    sys.path.insert(0, os.path.dirname(old_src))
    old = importlib.import_module("cloupe_extract_old.extract")
    evaluate("OLD (HEAD, 0.4.0)", old.stitch_tiles)
