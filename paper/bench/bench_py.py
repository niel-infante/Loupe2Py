"""One Table 2 benchmark run (Python readers). Called by table2_benchmark.sh
under /usr/bin/time -l; prints one RESULT line.

    python bench_py.py <case> <sample>

Cases (sample = crc | kidney):
  loupe2py              cloupe_to_anndata(<.cloupe>)                  image at 2 um per pixel
  loupe2py_noimage      cloupe_to_anndata(<.cloupe>, include_image=False)
  loupe2py_spatialdata  cloupe_to_spatialdata(<.cloupe>)              lazy image pyramid; polygons
  scanpy_h5             scanpy.read_10x_h5(<filtered .h5>) + positions into obsm['spatial']
                        (binned: tissue_positions.parquet; cells: none in Space Ranger's output)
  spatialdata_io        spatialdata_io.visium_hd(<outs>, bin_size=8)   (binned)
                        spatialdata_io.visium_hd(<outs>, load_segmentations_only=True) (cells)
squidpy.read.visium() is not benchmarked: it reads only tissue_positions.csv /
tissue_positions_list.csv and fails on Visium HD's tissue_positions.parquet.
"""
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import common as C  # noqa: E402


def main(case, key):
    s = C.SAMPLES[key]
    import contextlib
    import io
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        if case == "loupe2py":
            from loupe2py import cloupe_to_anndata
            obj = cloupe_to_anndata(C.path(s["cloupe"]))
        elif case == "loupe2py_noimage":
            from loupe2py import cloupe_to_anndata
            obj = cloupe_to_anndata(C.path(s["cloupe"]), include_image=False)
        elif case == "loupe2py_spatialdata":
            from loupe2py import cloupe_to_spatialdata
            obj = cloupe_to_spatialdata(C.path(s["cloupe"]))
        elif case == "scanpy_h5":
            import numpy as np
            import pandas as pd
            import scanpy as sc
            obj = sc.read_10x_h5(C.path(s["matrix"]))
            if s["positions"]:
                pos = pd.read_parquet(C.path(s["positions"])).set_index("barcode").loc[obj.obs_names]
                obj.obsm["spatial"] = pos[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(np.float64)
        elif case == "spatialdata_io":
            import spatialdata_io
            if s["positions"]:
                obj = spatialdata_io.visium_hd(C.path(s["outs"]), bin_size=8)
            else:
                obj = spatialdata_io.visium_hd(C.path(s["outs"]), load_segmentations_only=True)
        else:
            raise SystemExit(f"unknown case {case}")
    secs = time.perf_counter() - t0
    if hasattr(obj, "tables"):
        t = next(iter(obj.tables.values()))
        shape = t.shape
    else:
        shape = obj.shape
    print(f"RESULT\tcase={case}\tsample={key}\telapsed={secs:.3f}\tn_obs={shape[0]}\tn_var={shape[1]}",
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
