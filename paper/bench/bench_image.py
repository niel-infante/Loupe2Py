"""One tissue-image benchmark run. Called by image_benchmark.sh under
/usr/bin/time -l; prints one RESULT line.

    python bench_image.py <case> <sample>

Reconstructs the tissue image from the .cloupe exactly as read_cloupe() does
(stitch_image() on the file's tile pyramid, then a uint8 array), without the
count matrix, so the time and memory are the image's alone. Cases
(sample = crc | kidney):
  default     the whole image at the default 2 um per pixel (read_cloupe()'s
              target_image_size(); what cloupe_to_anndata()/cloupe_to_seurat() load)
  full        the whole image at native resolution (um_per_px=None)
  region_1mm  a 1 mm x 1 mm window at native resolution, centred on the image:
              only the tiles it intersects are decoded (stitch_image(region=...))
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import common as C  # noqa: E402
from cloupe_extract._vendor.cloupe import Cloupe  # noqa: E402
from cloupe_extract.extract import (  # noqa: E402
    _mpp_from_index, stitch_image, target_image_size)

DEFAULT_UM_PER_PX = 2.0
REGION_UM = 1000.0


def main(case, key):
    s = C.SAMPLES[key]
    cl = Cloupe(C.path(s["cloupe"]), load_csr=False)
    width, height = cl.index_block["SpatialImageTiles"][0]["Dims"]
    mpp = _mpp_from_index(cl)
    t0 = time.perf_counter()
    if case == "default":
        img = stitch_image(cl, target_size=target_image_size((width, height), mpp, DEFAULT_UM_PER_PX))
    elif case == "full":
        img = stitch_image(cl)
    elif case == "region_1mm":
        side = int(round(REGION_UM / mpp))
        x0, y0 = width // 2 - side // 2, height // 2 - side // 2
        img = stitch_image(cl, region=(x0, y0, x0 + side, y0 + side))
    else:
        raise SystemExit(f"unknown case {case}")
    arr = np.asarray(img, dtype=np.uint8)
    secs = time.perf_counter() - t0
    print(f"RESULT\tcase={case}\tsample={key}\telapsed={secs:.3f}\twidth={arr.shape[1]}"
          f"\theight={arr.shape[0]}\tnative_width={width}\tnative_height={height}"
          f"\tnative_um_per_px={mpp:.6f}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
