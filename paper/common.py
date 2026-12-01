"""Shared paths and readers for the paper's reproduction scripts.

Every script finds its data under one directory, $LOUPE_PAPER_DATA
(default: paper/data next to this file), laid out by 00_download.sh:

    crc_dataset/cloupe_008um.cloupe
    crc_dataset/binned_outputs/square_008um/...        official 8 um bins
    crc_dataset/Visium_HD_Human_Colon_Cancer_tissue_image.btf
    kidney_cellseg/cloupe_cell.cloupe
    kidney_cellseg/official/segmented_outputs/...      official cell segmentation
    phase4/<sample>/<sample>_<file>                    support-matrix samples
    phase4/<sample>/official/...

Outputs go to paper/results/ (tables, JSON) and paper/figures/.
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.environ.get("LOUPE_PAPER_DATA", os.path.join(HERE, "data")))
RESULTS = os.path.join(HERE, "results")
FIGURES = os.path.join(HERE, "figures")

# The two Table 1 / Table 2 samples (shared with the R scripts).
with open(os.path.join(HERE, "samples.json")) as _f:
    SAMPLES = {k: v for k, v in json.load(_f).items() if not k.startswith("_")}


def path(rel):
    """Absolute path of a file under DATA (None stays None)."""
    return None if rel is None else os.path.join(DATA, rel)


def require(*rels):
    for r in rels:
        if r is not None and not os.path.exists(path(r)):
            raise SystemExit(f"missing input {path(r)}\n"
                             f"Run paper/00_download.sh (data dir: {DATA}, "
                             "override with LOUPE_PAPER_DATA).")


def read_official_matrix(h5):
    """Official filtered matrix straight from the 10x HDF5, no float32 detour:
    (CSC features x barcodes int64, barcodes, feature_ids, feature_types,
    software_version)."""
    import h5py
    import scipy.sparse
    with h5py.File(h5, "r") as f:
        g = f["matrix"]
        shape = tuple(g["shape"][:])
        m = scipy.sparse.csc_matrix(
            (g["data"][:].astype(np.int64), g["indices"][:], g["indptr"][:]), shape=shape)
        dec = lambda a: [x.decode() for x in a[:]]
        sv = f.attrs.get("software_version", b"")
        sv = sv.decode() if isinstance(sv, bytes) else str(sv)
        return (m, dec(g["barcodes"]), dec(g["features"]["id"]),
                dec(g["features"]["feature_type"]), sv)


def software_version(h5):
    import h5py
    with h5py.File(h5, "r") as f:
        sv = f.attrs.get("software_version", b"")
    sv = sv.decode() if isinstance(sv, bytes) else str(sv)
    return sv if sv.startswith("spaceranger") else f"spaceranger-{sv}"


def official_clusterings(analysis_dir):
    """{name: Series(barcode -> int cluster)} for graph-based and k-means
    gene-expression clusterings in a Space Ranger analysis/ directory."""
    import glob
    import re
    out = {}
    for csv in sorted(glob.glob(os.path.join(analysis_dir, "clustering", "*", "clusters.csv"))):
        name = os.path.basename(os.path.dirname(csv))
        if name.startswith("antibody_capture_"):
            continue
        name = re.sub(r"^gene_expression_", "", name)
        out[name] = pd.read_csv(csv).set_index("Barcode")["Cluster"]
    return out


def cloupe_clustering_name(official_name, available):
    """Map a Space Ranger clustering directory name to the .cloupe's own name:
    graphclust -> "Graph-based", kmeans_K_clusters -> "K-means (K=K)"."""
    import re
    if official_name == "graphclust":
        return "Graph-based" if "Graph-based" in available else None
    k = re.match(r"kmeans_(\d+)_clusters", official_name)
    if k:
        return next((n for n in available if n.endswith(f"(K={k.group(1)})")), None)
    return None


def official_umap(analysis_dir):
    import glob
    hits = (sorted(glob.glob(os.path.join(analysis_dir, "umap", "gene_expression_2_components", "projection.csv")))
            or sorted(glob.glob(os.path.join(analysis_dir, "umap", "2_components", "projection.csv"))))
    return pd.read_csv(hits[0]).set_index("Barcode") if hits else None


def official_geojson_rings(geojson):
    """{barcode: (n, 2) float64 vertex array} from Space Ranger's
    cell_segmentations.geojson, parsed with the json module (deliberately not
    cloupe_extract's own fast parser, so this side is independent)."""
    with open(geojson) as f:
        gj = json.load(f)
    out = {}
    for feat in gj["features"]:
        geom = feat["geometry"]
        if geom["type"] != "Polygon" or len(geom["coordinates"]) != 1:
            raise ValueError(f"unexpected geometry {geom['type']} with "
                             f"{len(geom['coordinates'])} ring(s)")
        bc = "cellid_%09d-1" % int(feat["properties"]["cell_id"])
        out[bc] = np.asarray(geom["coordinates"][0], dtype=np.float64)
    return out


def write_json(obj, name):
    os.makedirs(RESULTS, exist_ok=True)
    p = os.path.join(RESULTS, name)
    with open(p, "w") as f:
        json.dump(obj, f, indent=1, default=_json_default)
    print(f"wrote {p}")
    return p


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)
