"""Image registration: .cloupe reconstruction vs. Space Ranger's hires image.

Reconstructs the tissue image from a .cloupe file at Space Ranger's own hires
scale (tissue_hires_scalef), then measures the residual shift against
tissue_hires_image.png by phase correlation on a 3x3 grid of 192 px patches
spanning the capture area (10th-90th percentile of barcode positions).
Featureless patches (grey-level s.d. < 4) are skipped, and the correlation
peak is sought within +-24 hires px. Offsets are
reported in native full-resolution pixels and in microns. The global Pearson
r over all pixels is reported too, but it mixes registration with JPEG/PNG
compression and resampling differences, so the offset is the metric.

Usage:
  python registration_check.py <cloupe> <official spatial/ dir> [old_pkg_dir]

old_pkg_dir (optional) is a copy of a previous cloupe_extract package,
renamed to the importable name `cloupe_extract_old`, to compare the pre-fix
stitching against the current one (used for the response-letter numbers).

Results on the public CRC sample (2026-11-27, cloupe_extract 0.4.0 vs the
Phase 1 fix; measured then by resizing to the PNG's own size):
  0.4.0 (511 px tile stride): r = 0.7952, max offset 115.7 px (31.7 um)
  fixed (Deep Zoom layout):   r = 0.9983, max offset   0.7 px ( 0.2 um)
Current numbers: results/table1_python.json and results/tableS1.json.

Used by table1_concordance.py.
"""
import importlib
import json
import logging
import os
import sys

import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
PATCH = 192
MIN_TEXTURE_SD = 4.0   # grey levels; flatter patches give no reliable peak


def phase_shift(a, b, max_shift=None):
    """Subpixel (dy, dx) such that b ~= a shifted by (dy, dx), and the
    height of the phase-correlation peak. With max_shift, the peak is sought
    only within +-max_shift px (a larger apparent shift between two copies of
    the same image is a spurious peak, e.g. on a featureless patch)."""
    a = a - a.mean()
    b = b - b.mean()
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    F = np.fft.fft2(a * win) * np.conj(np.fft.fft2(b * win))
    r = np.fft.ifft2(F / (np.abs(F) + 1e-9)).real
    if max_shift is not None:
        yy = np.minimum(np.arange(r.shape[0]), r.shape[0] - np.arange(r.shape[0]))
        xx = np.minimum(np.arange(r.shape[1]), r.shape[1] - np.arange(r.shape[1]))
        r = np.where((yy[:, None] <= max_shift) & (xx[None, :] <= max_shift), r, -np.inf)
    iy, ix = np.unravel_index(np.argmax(r), r.shape)
    peak = float(r[iy, ix])
    r = np.where(np.isfinite(r), r, 0.0)

    def sub(c, n, get):
        lo, mid, hi = get((c - 1) % n), get(c), get((c + 1) % n)
        den = lo - 2 * mid + hi
        return c + (0.5 * (lo - hi) / den if den != 0 else 0)

    dy = sub(iy, r.shape[0], lambda k: r[k, ix])
    dx = sub(ix, r.shape[1], lambda k: r[iy, k])
    if dy > r.shape[0] / 2:
        dy -= r.shape[0]
    if dx > r.shape[1] / 2:
        dx -= r.shape[1]
    return -dy, -dx, peak


def measure(cloupe_path, spatial_dir, stitch=None, verbose=True, scalefactors=None):
    """Registration offsets of the reconstruction against the official hires
    image. `stitch(cloupe_obj, target_size)` defaults to the current
    cloupe_extract.stitch_image (colour composite for IF)."""
    from cloupe_extract._vendor.cloupe import Cloupe
    from cloupe_extract.extract import get_spatial_projection, stitch_image
    stitch = stitch or (lambda cl, size: stitch_image(cl, target_size=size))

    logging.disable(logging.CRITICAL)
    official = Image.open(os.path.join(spatial_dir, "tissue_hires_image.png")).convert("L")
    # Visium HD keeps scalefactors_json.json per bin size, beside its hires image
    # only in binned_outputs/square_NNNum/spatial/; pass it when they differ.
    sf = json.load(open(scalefactors or os.path.join(spatial_dir, "scalefactors_json.json")))
    cl = Cloupe(cloupe_path, load_csr=False)
    W, H = cl.index_block["SpatialImageTiles"][0]["Dims"]
    sp = get_spatial_projection(cl)
    # Space Ranger < 2 does not write microns_per_pixel; the .cloupe has it.
    mpp = sf.get("microns_per_pixel") or sp.get("microns_per_pixel")
    pc, pr = np.asarray(sp["pxl_col"], float), np.asarray(sp["pxl_row"], float)
    ok = np.isfinite(pc) & np.isfinite(pr)
    pc, pr = pc[ok], pr[ok]
    s = official.size[0] / W

    # Render at Space Ranger's own (uniform) scale factor, not at the PNG's
    # size: the PNG's height/width are rounded, so resizing to them would
    # scale x and y slightly differently and show up as an offset growing
    # across the image. Compare the overlap.
    s = sf["tissue_hires_scalef"]
    target = (int(round(W * s)), int(round(H * s)))
    off = np.asarray(official, dtype=float)
    rec = np.asarray(stitch(cl, target).convert("L"), dtype=float)
    h, w = min(off.shape[0], rec.shape[0]), min(off.shape[1], rec.shape[1])
    off, rec = off[:h, :w], rec[:h, :w]
    r_all = float(np.corrcoef(rec.ravel(), off.ravel())[0, 1])
    xs = np.linspace(np.percentile(pc, 10), np.percentile(pc, 90), 3) * s
    ys = np.linspace(np.percentile(pr, 10), np.percentile(pr, 90), 3) * s
    patches = []
    for y in ys:
        for x in xs:
            y0 = int(max(0, min(int(y - PATCH / 2), h - PATCH)))
            x0 = int(max(0, min(int(x - PATCH / 2), w - PATCH)))
            a, b = off[y0:y0 + PATCH, x0:x0 + PATCH], rec[y0:y0 + PATCH, x0:x0 + PATCH]
            p = {"native_x": x / s, "native_y": y / s, "texture_sd": float(a.std())}
            if a.std() < MIN_TEXTURE_SD:
                p["skipped"] = "featureless patch"
            else:
                dy, dx, peak = phase_shift(a, b, max_shift=PATCH // 8)
                p.update({"dx_px": dx / s, "dy_px": dy / s, "peak": peak,
                          "offset_px": float(np.hypot(dx, dy) / s)})
            patches.append(p)
    used = [p for p in patches if "offset_px" in p]
    if not used:
        raise ValueError("no textured patch to measure registration on")
    worst = max(p["offset_px"] for p in used)
    res = {"official_hires_size": list(official.size), "native_size": [W, H],
           "hires_scalef_json": s, "rendered_size": list(target),
           "patches_used": len(used), "patches_total": len(patches),
           "microns_per_pixel": mpp, "pearson_r": r_all, "patches": patches,
           "max_offset_px": worst, "max_offset_um": worst * mpp}
    if verbose:
        print(f"  official hires {official.size}; Pearson r = {r_all:.4f}")
        for p in patches:
            print(f"  patch at native ({p['native_x']:7.0f},{p['native_y']:7.0f}): " + (
                f"dx={p['dx_px']:6.2f} dy={p['dy_px']:6.2f} native px" if "offset_px" in p
                else p["skipped"]))
        print(f"  max |offset| = {worst:.2f} native px = {worst * mpp:.2f} um")
    return res


def main(argv):
    cloupe_path, spatial_dir = argv[0], argv[1]
    print("== current cloupe_extract")
    measure(cloupe_path, spatial_dir)
    if len(argv) > 2:
        sys.path.insert(0, os.path.dirname(argv[2]))
        old = importlib.import_module("cloupe_extract_old.extract")
        print("== old cloupe_extract")
        measure(cloupe_path, spatial_dir, stitch=lambda cl, size: old.stitch_tiles(cl, target_size=size))


if __name__ == "__main__":
    main(sys.argv[1:])
