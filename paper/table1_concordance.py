"""Table 1, Python front end: loupe2py output vs. official Space Ranger output.

    python paper/table1_concordance.py [crc] [kidney]      -> results/table1_python.json

Reads each .cloupe with loupe2py.cloupe_to_anndata() (and, for the cell
segmentation, cloupe_to_spatialdata() for the polygons), then compares what a
user gets against the official Space Ranger files for the same run. The
official side is read independently: the 10x HDF5 with h5py (int64, no
float32 detour), positions from tissue_positions.parquet, the polygons from
cell_segmentations.geojson with the json module, centroids with shapely.

Metrics (definitions are repeated in the Table 1 footnote, table1_render.py):
  barcodes      set equality with the official filtered matrix
  features      feature IDs identical and in the same order
  matrix        entries that differ, over every barcode x feature, after
                aligning by barcode and feature ID; nonzeros on both sides
  array         array_row/array_col vs official: exact matches (binned only;
                parsed from the barcode, so exact by construction)
  positions     max |delta| of pxl_row/pxl_col in full-resolution px and um
                (cells: polygon centroid vs shapely's centroid of the official
                polygon)
  scalefactors  spot_diameter_fullres and microns_per_pixel vs scalefactors_json
  clusterings   graph-based + k-means K=2..10: identical partition and labels
  umap          max |delta| on shared barcodes; NaN rows == barcodes absent
                from the official projection.csv
  polygons      cells whose vertex arrays are identical to the official ones
  registration  max phase-correlation offset of the reconstructed image vs
                tissue_hires_image.png (shared core, see registration_check.py)
  native_image  every pixel of the native-resolution reconstruction vs the
                source microscope image given to Space Ranger (image_identity.py)
"""
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import image_identity  # noqa: E402
import registration_check  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)


def _matrix(adata, h5):
    M, obc, ofid, oftype, sv = C.read_official_matrix(h5)
    cbc = list(adata.obs_names)
    cfid = list(adata.var["gene_ids"])
    res = {"barcodes": {"cloupe": len(cbc), "official": len(obc),
                        "identical_set": set(cbc) == set(obc),
                        "only_cloupe": len(set(cbc) - set(obc)),
                        "only_official": len(set(obc) - set(cbc))},
           "features": {"cloupe": len(cfid), "official": len(ofid),
                        "identical_order": cfid == ofid,
                        "identical_set": set(cfid) == set(ofid)}}
    oi = {b: i for i, b in enumerate(obc)}
    of = {f: i for i, f in enumerate(ofid)}
    shared_bc = [i for i, b in enumerate(cbc) if b in oi]
    shared_f = [j for j, f in enumerate(cfid) if f in of]
    A = adata.X[shared_bc][:, shared_f].T.tocsc().astype(np.int64)          # features x barcodes
    B = M[[of[cfid[j]] for j in shared_f]][:, [oi[cbc[i]] for i in shared_bc]].tocsc()
    A.sort_indices(); B.sort_indices()
    if (A.shape == B.shape and np.array_equal(A.indptr, B.indptr)
            and np.array_equal(A.indices, B.indices) and np.array_equal(A.data, B.data)):
        diff = 0
    else:
        diff = int((A != B).nnz)
    res["matrix"] = {"entries_compared": int(A.shape[0]) * int(A.shape[1]),
                     "differing_entries": diff, "nnz_cloupe": int(A.nnz), "nnz_official": int(B.nnz),
                     "total_counts_cloupe": int(A.sum()), "total_counts_official": int(B.sum())}
    return res, sv


def _positions_binned(adata, parquet, mpp):
    pos = pd.read_parquet(parquet).set_index("barcode")
    bcs = adata.obs_names[adata.obs_names.isin(pos.index)]
    p = pos.loc[bcs]
    xy = pd.DataFrame(adata.obsm["spatial"], index=adata.obs_names, columns=["col", "row"]).loc[bcs]
    dcol = np.abs(xy["col"].to_numpy() - p["pxl_col_in_fullres"].to_numpy(float))
    drow = np.abs(xy["row"].to_numpy() - p["pxl_row_in_fullres"].to_numpy(float))
    worst = float(max(dcol.max(), drow.max()))
    ar = adata.obs.loc[bcs, "array_row"].to_numpy() == p["array_row"].to_numpy()
    ac = adata.obs.loc[bcs, "array_col"].to_numpy() == p["array_col"].to_numpy()
    return ({"compared": len(bcs), "max_abs_diff_px": worst, "max_abs_diff_um": worst * mpp},
            {"compared": len(bcs), "row_exact": int(ar.sum()), "col_exact": int(ac.sum()),
             "all_exact": bool(ar.all() and ac.all())})


def _positions_cells(adata, rings, mpp):
    import shapely
    bcs = [b for b in adata.obs_names if b in rings]
    lens = np.array([len(rings[b]) for b in bcs])
    polys = shapely.from_ragged_array(
        shapely.GeometryType.POLYGON, np.concatenate([rings[b] for b in bcs]),
        (np.concatenate([[0], np.cumsum(lens)]), np.arange(len(bcs) + 1)))
    cen = shapely.centroid(polys)
    ox, oy = shapely.get_x(cen), shapely.get_y(cen)
    xy = pd.DataFrame(adata.obsm["spatial"], index=adata.obs_names, columns=["col", "row"]).loc[bcs]
    d = np.maximum(np.abs(xy["col"].to_numpy() - ox), np.abs(xy["row"].to_numpy() - oy))
    nan = int(np.isnan(adata.obsm["spatial"]).any(axis=1).sum())
    return {"compared": len(bcs), "max_abs_diff_px": float(np.nanmax(d)),
            "max_abs_diff_um": float(np.nanmax(d)) * mpp, "nan_positions": nan,
            "reference": "shapely centroid of the official polygon"}


def _scalefactors(adata, sf_json):
    import json
    off = json.load(open(sf_json))
    lib = adata.obs["library_id"].iloc[0]
    mine = adata.uns["spatial"][lib]["scalefactors"]
    out = {}
    for k in ("spot_diameter_fullres", "microns_per_pixel", "bin_size_um"):
        if k in off:
            a, b = mine.get(k), off[k]
            out[k] = {"cloupe": a, "official": b,
                      "rel_diff": None if a is None else abs(a - b) / abs(b)}
    return out


def _clusterings(adata, analysis):
    official = C.official_clusterings(analysis)
    mine = {c[3:]: adata.obs[c] for c in adata.obs.columns
            if c.startswith("sr_") and c != "sr_in_secondary_analysis"}
    out = {}
    for name, ser in official.items():
        cn = C.cloupe_clustering_name(name, mine)
        if cn is None:
            out[name] = {"matched": False}
            continue
        lab = mine[cn]
        both = ser.index.intersection(lab.index)
        num = lab.loc[both].astype(str).str.replace("Cluster ", "", regex=False).astype(int)
        unassigned = lab.isna()
        out[name] = {"matched": True, "cloupe_name": cn, "compared": len(both),
                     "labels_identical": bool((num.to_numpy() == ser.loc[both].to_numpy()).all()),
                     "official_rows": len(ser),
                     "unassigned_cloupe": int(unassigned.sum()),
                     "unassigned_are_official_omissions":
                         set(lab.index[unassigned]) == set(lab.index) - set(ser.index)}
    n_ok = sum(1 for v in out.values() if v.get("labels_identical"))
    return {"identical": n_ok, "total": len(out), "detail": out}


def _umap(adata, analysis):
    u = C.official_umap(analysis)
    if u is None or "X_umap" not in adata.obsm:
        return "n/a"
    emb = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names)
    both = u.index.intersection(emb.index)
    nan = emb.isna().all(axis=1)
    return {"compared": len(both),
            "max_abs_diff": float(np.abs(emb.loc[both].to_numpy() - u.loc[both].to_numpy()).max()),
            "nan_rows": int(nan.sum()),
            "nan_set_equals_official_omissions": set(emb.index[nan]) == set(emb.index) - set(u.index)}


def _polygons(cloupe, rings):
    from loupe2py import cloupe_to_spatialdata
    sd = cloupe_to_spatialdata(cloupe, include_image=False)
    key = next(k for k in sd.shapes if k.endswith("_cell_segmentations"))
    gdf = sd.shapes[key]
    import shapely
    n_same = 0
    worst = 0.0
    bad = []
    for bc, geom in zip(gdf.index, gdf.geometry):
        ref = rings.get(bc)
        mine = np.asarray(shapely.get_coordinates(geom.exterior))
        if ref is not None and mine.shape == ref.shape:
            d = float(np.abs(mine - ref).max())
            worst = max(worst, d)
            if d == 0.0:
                n_same += 1
                continue
        if len(bad) < 5:
            bad.append(bc)
    return {"cloupe_polygons": len(gdf), "official_polygons": len(rings),
            "identical": n_same, "max_abs_vertex_diff_px": worst,
            "only_official": len(set(rings) - set(gdf.index)),
            "only_cloupe": len(set(gdf.index) - set(rings)), "examples_not_identical": bad}


def _versions():
    from importlib.metadata import version
    return {p: version(p) for p in ("loupe2py", "cloupe_extract", "anndata", "spatialdata")}


def run(key):
    from loupe2py import cloupe_to_anndata
    s = C.SAMPLES[key]
    C.require(s["cloupe"], s["matrix"], s["spatial"], s["analysis"], s["positions"], s["geojson"])
    cloupe = C.path(s["cloupe"])
    sf_json = os.path.join(C.path(s["spatial"]), "scalefactors_json.json")
    import json
    mpp = json.load(open(sf_json))["microns_per_pixel"]
    print(f"== {key}: {cloupe}")
    t0 = time.time()
    adata = cloupe_to_anndata(cloupe, include_image=False)
    print(f"  cloupe_to_anndata: {time.time() - t0:.0f} s")

    res = {"sample": s["title"], "mode": s["mode"], "dataset_id": s["dataset_id"],
           "cloupe_file": os.path.basename(cloupe), "front_end": "loupe2py.cloupe_to_anndata",
           "provenance": dict(adata.uns.get("cloupe_provenance", {})),
           "cloupe_format_info": dict(adata.uns.get("cloupe_format_info", {})),
           "versions": _versions()}
    m, sv = _matrix(adata, C.path(s["matrix"]))
    res.update(m)
    res["software_version"] = sv
    res["scalefactors"] = _scalefactors(adata, sf_json)
    rings = None
    if s["positions"]:
        res["positions"], res["array"] = _positions_binned(adata, C.path(s["positions"]), mpp)
    else:
        rings = C.official_geojson_rings(C.path(s["geojson"]))
        res["positions"] = _positions_cells(adata, rings, mpp)
        res["array"] = "n/a: cells have no grid indices"
    res["clusterings"] = _clusterings(adata, C.path(s["analysis"]))
    res["umap"] = _umap(adata, C.path(s["analysis"]))
    res["user_annotations"] = {"celltracks": [c for c in adata.obs.columns if not c.startswith(
        ("sr_", "library_id", "total_counts", "n_genes", "pct_counts", "in_tissue", "array_"))],
        "status": "pending: needs a Loupe Browser-annotated file and Loupe's own CSV export"}
    del adata
    if rings is not None:
        t0 = time.time()
        res["polygons"] = _polygons(cloupe, rings)
        print(f"  polygons: {time.time() - t0:.0f} s")
    else:
        res["polygons"] = "n/a: binned file"
    t0 = time.time()
    res["registration"] = registration_check.measure(cloupe, C.path(s["spatial"]))
    print(f"  registration: {time.time() - t0:.0f} s")
    if s.get("source_image") and os.path.exists(C.path(s["source_image"])):
        print("  native image vs source image (every pixel) ...")
        res["native_image"] = image_identity.compare_native(cloupe, C.path(s["source_image"]))
    else:
        res["native_image"] = "n/a: source image not downloaded"
    return res


def main(argv):
    keys = [a for a in argv if a in C.SAMPLES] or list(C.SAMPLES)
    out = {}
    prev = os.path.join(C.RESULTS, "table1_python.json")
    if os.path.exists(prev) and set(keys) != set(C.SAMPLES):
        import json
        out = json.load(open(prev))
    for k in keys:
        out[k] = run(k)
    C.write_json(out, "table1_python.json")


if __name__ == "__main__":
    main(sys.argv[1:])
