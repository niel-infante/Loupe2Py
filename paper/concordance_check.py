"""Concordance of cloupe_extract.read_cloupe() against official Space Ranger output.

Usage:
    python concordance_check.py <file.cloupe> <official_dir> [--json out.json]

<official_dir> is (part of) a Space Ranger outs/ tree for the same run. The
script finds, across Space Ranger 1.x-4.x layouts:
  - the filtered matrix: filtered_feature_bc_matrix.h5, or
    filtered_feature_cell_matrix.h5 (Visium HD cell segmentation), or
    binned_outputs/square_NNNum/filtered_feature_bc_matrix.h5;
  - positions: spatial/tissue_positions.parquet | tissue_positions.csv |
    tissue_positions_list.csv (headerless, Space Ranger 1.x);
  - spatial/scalefactors_json.json;
  - analysis/umap/*2_components/projection.csv and
    analysis/clustering/*graphclust/clusters.csv (+ kmeans).

Metrics (each reported, never silently skipped; "n/a" with the reason when
an input is missing):
  barcodes      set equality vs the official filtered matrix
  features      set equality of feature IDs, per feature type
  matrix        full-matrix equality: number of differing entries (int64)
  totals        total UMI per feature type, summed in int64 (scanpy's
                float32 .X loses integers above 2^24 -- never sum that)
  positions     max |delta| of pxl_row/pxl_col vs the official positions
  array         array_row/array_col: exact-match fraction and max |delta|
  spot_diameter vs official scalefactors spot_diameter_fullres
  umap          max |delta| on barcodes in both; NaN set vs official omissions
  clusters      graph-based + k-means: identical partitions and labels
                ("Cluster 6" in the .cloupe vs 6 in the CSV)

Used in roadmap Phase 4 (support matrix) and Phase 5 (Table 1).
"""
import glob
import json
import logging
import os
import re
import sys

import numpy as np
import pandas as pd

logging.disable(logging.CRITICAL)


def _first(paths):
    for p in paths:
        hits = sorted(glob.glob(p))
        if hits:
            return hits[0]
    return None


def find_official(d, layout=None, bin_size_um=None):
    """Official files under <d>. When <d> is a whole Visium HD outs/ tree,
    descend into the part matching the .cloupe: segmented_outputs/ for a
    cell-segmentation file, binned_outputs/square_NNNum/ for a binned one
    (otherwise the 8 um bin matrix and the cell matrix are both candidates)."""
    if layout == "visium_hd_cells" and os.path.isdir(f"{d}/segmented_outputs"):
        d = f"{d}/segmented_outputs"
    elif layout == "visium_hd_bins" and bin_size_um:
        sub = f"{d}/binned_outputs/square_{int(round(bin_size_um)):03d}um"
        if os.path.isdir(sub):
            d = sub
    return {
        "matrix": _first([f"{d}/filtered_feature_bc_matrix.h5", f"{d}/*filtered_feature_bc_matrix.h5",
                          f"{d}/filtered_feature_cell_matrix.h5", f"{d}/segmented_outputs/filtered_feature_cell_matrix.h5",
                          f"{d}/binned_outputs/square_008um/filtered_feature_bc_matrix.h5",
                          f"{d}/square_008um/filtered_feature_bc_matrix.h5"]),
        "positions": _first([f"{d}/spatial/tissue_positions.parquet", f"{d}/spatial/tissue_positions.csv",
                             f"{d}/spatial/tissue_positions_list.csv",
                             f"{d}/binned_outputs/square_008um/spatial/tissue_positions.parquet",
                             f"{d}/square_008um/spatial/tissue_positions.parquet"]),
        "scalefactors": _first([f"{d}/spatial/scalefactors_json.json",
                                f"{d}/binned_outputs/square_008um/spatial/scalefactors_json.json",
                                f"{d}/square_008um/spatial/scalefactors_json.json",
                                f"{d}/segmented_outputs/spatial/scalefactors_json.json"]),
        # Gene expression UMAP first: antibody files also have
        # antibody_capture_2_components, which sorts before it.
        "umap": _first([f"{d}/analysis/umap/gene_expression_2_components/projection.csv",
                        f"{d}/analysis/umap/2_components/projection.csv",
                        f"{d}/*/analysis/umap/gene_expression_2_components/projection.csv",
                        f"{d}/binned_outputs/square_008um/analysis/umap/gene_expression_2_components/projection.csv"]),
        "clustering_dir": _first([f"{d}/analysis/clustering", f"{d}/*/analysis/clustering",
                                  f"{d}/binned_outputs/square_008um/analysis/clustering"]),
    }


def read_positions(path):
    if path.endswith(".parquet"):
        df = pd.read_parquet(path)
    elif path.endswith("tissue_positions_list.csv"):
        df = pd.read_csv(path, header=None, names=["barcode", "in_tissue", "array_row", "array_col",
                                                   "pxl_row_in_fullres", "pxl_col_in_fullres"])
    else:
        df = pd.read_csv(path)
    return df.set_index("barcode")


def read_official_matrix(path):
    """Official filtered matrix as (CSC features x barcodes int64, barcodes,
    feature_ids, feature_types), straight from the 10x HDF5 -- no scanpy
    float32 conversion."""
    import h5py
    import scipy.sparse
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        shape = tuple(g["shape"][:])
        m = scipy.sparse.csc_matrix((g["data"][:].astype(np.int64), g["indices"][:], g["indptr"][:]),
                                    shape=shape)
        dec = lambda a: [x.decode() for x in a[:]]
        return m, dec(g["barcodes"]), dec(g["features"]["id"]), dec(g["features"]["feature_type"])


def compare(cloupe_path, official_dir, version_check=False, layout_check=False):
    from cloupe_extract import read_cloupe
    d = read_cloupe(cloupe_path, include_image=False, version_check=version_check,
                    layout_check=layout_check, verbose=False)
    off = find_official(official_dir, d.format_info.get("layout"), d.scalefactors.get("bin_size_um"))
    res = {"cloupe": os.path.basename(cloupe_path), "official_files": off,
           "format_warnings": d.format_info["warnings"], "layout": d.format_info.get("layout"),
           "feature_types_cloupe": {t: d.feature_types.count(t) for t in sorted(set(d.feature_types))},
           "n_barcodes": d.n_barcodes, "n_features": d.n_features}

    # ---- matrix / barcodes / features
    if off["matrix"]:
        M, obc, ofid, oftype = read_official_matrix(off["matrix"])
        obc_set, ofid_set, cbc_set = set(obc), set(ofid), set(d.barcodes)
        res["barcodes"] = {"cloupe": d.n_barcodes, "official": len(obc),
                           "set_equal": cbc_set == obc_set,
                           "only_cloupe": len(cbc_set - obc_set),
                           "only_official": len(obc_set - cbc_set)}
        types = sorted(set(oftype))
        res["feature_types_official"] = {t: oftype.count(t) for t in types}
        cfid_set = set(d.feature_ids)
        res["features"] = {"set_equal": cfid_set == ofid_set,
                           "only_cloupe": sorted(cfid_set - ofid_set)[:10],
                           "only_official": sorted(ofid_set - cfid_set)[:10],
                           "n_only_official": len(ofid_set - cfid_set)}
        shared_bc = [b for b in d.barcodes if b in obc_set]
        shared_f = [f for f in d.feature_ids if f in ofid_set]
        if shared_bc and shared_f:
            ci = {b: i for i, b in enumerate(d.barcodes)}; oi = {b: i for i, b in enumerate(obc)}
            cf = {f: i for i, f in enumerate(d.feature_ids)}; of = {f: i for i, f in enumerate(ofid)}
            A = d.counts[[cf[f] for f in shared_f], :][:, [ci[b] for b in shared_bc]].astype(np.int64)
            B = M[[of[f] for f in shared_f], :][:, [oi[b] for b in shared_bc]]
            diff = (A != B).nnz
            res["matrix"] = {"shared_barcodes": len(shared_bc), "shared_features": len(shared_f),
                             "differing_entries": int(diff), "cells_compared": len(shared_bc) * len(shared_f),
                             "nnz_cloupe": int(A.nnz), "nnz_official": int(B.nnz),
                             "total_cloupe": int(A.sum()), "total_official": int(B.sum())}
            per_type = {}
            for t in types:
                rows = [k for k, f in enumerate(shared_f) if oftype[of[f]] == t]
                per_type[t] = {"features": len(rows),
                               "total_cloupe": int(A[rows].sum()), "total_official": int(B[rows].sum())}
            res["totals_per_type"] = per_type
    else:
        res["matrix"] = "n/a: no official filtered matrix found"

    # ---- positions / array / spot diameter
    if off["positions"]:
        pos = read_positions(off["positions"])
        pos_set = set(pos.index)
        bcs = [b for b in d.barcodes if b in pos_set]
        idx = np.array([i for i, b in enumerate(d.barcodes) if b in pos_set], dtype=np.int64)
        if not len(idx):
            raise ValueError(f"no barcodes shared with {off['positions']}: wrong official files?")
        p = pos.loc[bcs]
        dx = np.abs(d.pxl_col[idx] - p["pxl_col_in_fullres"].to_numpy(float))
        dy = np.abs(d.pxl_row[idx] - p["pxl_row_in_fullres"].to_numpy(float))
        ar = np.abs(d.array_row[idx] - p["array_row"].to_numpy())
        ac = np.abs(d.array_col[idx] - p["array_col"].to_numpy())
        res["positions"] = {"compared": len(bcs), "max_abs_dx_px": float(np.nanmax(dx)), "max_abs_dy_px": float(np.nanmax(dy)),
                            "nan_positions": int(np.isnan(d.pxl_col[idx]).sum())}
        res["array"] = {"row_exact_frac": float((ar == 0).mean()), "col_exact_frac": float((ac == 0).mean()),
                        "max_abs_row": int(ar.max()), "max_abs_col": int(ac.max()),
                        "cloupe_all_zero": bool((d.array_row == 0).all() and (d.array_col == 0).all())}
    else:
        res["positions"] = "n/a: no official positions file (cell segmentation has none)"
    if off["scalefactors"]:
        sf = json.load(open(off["scalefactors"]))
        res["spot_diameter"] = {"cloupe": d.scalefactors.get("spot_diameter_fullres"),
                                "official": sf.get("spot_diameter_fullres"),
                                "cloupe_mpp": d.scalefactors.get("microns_per_pixel"),
                                "official_mpp": sf.get("microns_per_pixel"),
                                "official_bin_size_um": sf.get("bin_size_um")}

    # ---- UMAP
    if off["umap"] and d.embeddings:
        u = pd.read_csv(off["umap"]).set_index("Barcode")
        # Compare the UMAP specifically: older (55 um) files also carry a
        # t-SNE projection, listed before the UMAP.
        name = next((n for n in d.embeddings if n.lower() == "umap"), next(iter(d.embeddings)))
        emb = d.embeddings[name]
        bi = {b: i for i, b in enumerate(d.barcodes)}
        both = [b for b in u.index if b in bi]
        e = emb[[bi[b] for b in both]]
        res["umap"] = {"compared_embedding": name, "official_rows": len(u), "max_abs_diff": float(np.nanmax(np.abs(e - u.loc[both].to_numpy()))),
                       "nan_rows_cloupe": int(np.isnan(emb).all(1).sum()),
                       "nan_set_equals_official_omissions":
                           set(np.array(d.barcodes)[np.isnan(emb).all(1)]) == set(d.barcodes) - set(u.index)}
    # ---- clusterings
    if off["clustering_dir"] and d.clusterings:
        out = {}
        for csv in sorted(glob.glob(f"{off['clustering_dir']}/*/clusters.csv")):
            name = os.path.basename(os.path.dirname(csv))
            c = pd.read_csv(csv).set_index("Barcode")["Cluster"]
            k = re.search(r"kmeans_(\d+)_clusters", name)
            if name.startswith("antibody_capture_"):
                # .cloupe names: "Antibody Graph-based", and bare "2".."10" for k-means
                mine = "Antibody Graph-based" if "graphclust" in name else (k.group(1) if k else None)
            else:
                mine = ("Graph-based" if "graphclust" in name else
                        next((n for n in d.clusterings if k and n.endswith(f"(K={k.group(1)})")), None))
            if mine is None or mine not in d.clusterings:
                out[name] = "no matching clustering in .cloupe"; continue
            lab = pd.Series(d.clusterings[mine].values(), index=d.barcodes)
            both = c.index.intersection(lab.index)
            num = lab.loc[both].str.replace("Cluster ", "", regex=False).astype(int)
            out[name] = {"compared": len(both), "labels_identical": bool((num.to_numpy() == c.loc[both].to_numpy()).all()),
                         "unassigned_cloupe": int(lab.isna().sum())}
        res["clusters"] = out
    return res


def main(argv):
    cloupe, official = argv[0], argv[1]
    r = compare(cloupe, official)
    print(json.dumps(r, indent=1, default=str))
    if "--json" in argv:
        with open(argv[argv.index("--json") + 1], "w") as f:
            json.dump(r, f, indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv[1:])
