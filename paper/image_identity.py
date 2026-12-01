"""Native-resolution image vs. the source microscope image given to Space Ranger.

    python paper/image_identity.py <file.cloupe> <source image .btf/.tif>

Reconstructs the .cloupe tissue image at native resolution, one 512-row
strip at a time (cloupe_extract.stitch_image(region=...)), and compares every
pixel with the same strip of the source image (read lazily with tifffile +
zarr). Memory stays at a few strips; the 3.7-gigapixel CRC image takes a few
minutes. Visium HD .cloupe files store the image as lossless PNG tiles, so
the expected result is 0 differing pixels.

Used by table1_concordance.py.
"""
import logging
import sys
import time

import numpy as np


def compare_native(cloupe_path, source_path, strip=512, verbose=True):
    import tifffile
    import zarr
    from cloupe_extract._vendor.cloupe import Cloupe
    from cloupe_extract.extract import image_channels, is_multichannel_fluorescence, stitch_image

    logging.disable(logging.CRITICAL)
    cl = Cloupe(cloupe_path, load_csr=False)
    ts = cl.index_block["SpatialImageTiles"][0]
    W, H = ts["Dims"]
    if is_multichannel_fluorescence(image_channels(cl)):
        return {"status": "n/a: multichannel fluorescence (the .cloupe holds one tile set per channel)"}
    z = zarr.open(tifffile.imread(source_path, aszarr=True), mode="r")
    if isinstance(z, zarr.Group):        # pyramidal TIFF: level 0 is the full image
        z = z["0"]
    if tuple(z.shape[:2]) != (H, W):
        return {"status": f"size differs: source {tuple(z.shape[:2])}, .cloupe {(H, W)}"}
    t0 = time.time()
    n_diff = 0
    max_diff = 0
    for y0 in range(0, H, strip):
        y1 = min(H, y0 + strip)
        a = np.asarray(z[y0:y1, :])
        if a.ndim == 3:
            a = a[..., :3]
        b = np.asarray(stitch_image(cl, region=(0, y0, W, y1)).convert("RGB" if a.ndim == 3 else "L"))
        d = np.abs(a.astype(np.int16) - b.astype(np.int16))
        if d.ndim == 3:
            d = d.max(axis=2)
        n_diff += int(np.count_nonzero(d))
        max_diff = max(max_diff, int(d.max()))
        if verbose and (y0 // strip) % 20 == 0:
            print(f"  rows {y0:6d}-{y1:6d}: {n_diff:,} differing pixels so far "
                  f"({time.time() - t0:.0f} s)", flush=True)
    res = {"status": "compared", "source_name_in_cloupe": ts.get("Name"), "tile_format": ts.get("Format"),
           "size": [W, H], "pixels": W * H, "differing_pixels": n_diff, "max_abs_diff": max_diff,
           "seconds": round(time.time() - t0, 1)}
    if verbose:
        print(f"  {W}x{H}: {n_diff:,} of {W * H:,} pixels differ (max |diff| {max_diff})", flush=True)
    return res


if __name__ == "__main__":
    print(compare_native(sys.argv[1], sys.argv[2]))
