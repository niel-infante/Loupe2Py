"""Characterize .cloupe files: what's inside, and whether cloupe_extract accepts it.

Usage:
    python survey_cloupe.py <file.cloupe> [<file.cloupe> ...] [--json out.json]

Reads only index metadata, projections and a handful of image tiles (no
count matrix), so it is cheap even on multi-GB files. For each file it
reports:
  - internal format versions (container/run/matrix/projection) and whether
    cloupe_extract's version guard accepts them;
  - which top-level sections are populated;
  - barcode style (Visium HD bin "s_008um_...", cell "cellid_...", or plain
    16-mer spots) and the number of distinct "-N" barcode suffixes -- more
    than one means several libraries in one file, the spaceranger aggr layout;
  - projections (name, dims), CellSegs, number of image tile sets, tile
    levels, and the pixel mode / bit depth of a sample tile (IF images);
  - feature types present (gene expression vs antibody capture etc.);
  - provenance (sample name, pipeline name, image source).

Used for roadmap Phase 4 (support matrix, Supplementary Table S1).
"""
import collections
import io
import json
import logging
import os
import re
import sys

import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
logging.disable(logging.CRITICAL)

from cloupe_extract._vendor.cloupe import Cloupe
from cloupe_extract.extract import check_format_version, read_provenance


def barcode_style(barcodes):
    sample = barcodes[: min(2000, len(barcodes))]
    styles = collections.Counter()
    for bc in sample:
        if re.match(r"^s_\d+um_\d+_\d+-\d+$", bc):
            styles["visium_hd_bin"] += 1
        elif re.match(r"^cellid_\d+-\d+$", bc):
            styles["visium_hd_cell"] += 1
        elif re.match(r"^[ACGTN]{16}-\d+$", bc):
            styles["spot_16mer"] += 1
        else:
            styles["other"] += 1
    return dict(styles)


def suffixes(barcodes):
    c = collections.Counter(bc.rsplit("-", 1)[-1] if "-" in bc else "" for bc in barcodes)
    return dict(sorted(c.items()))


def sample_tile(cl, tile_set):
    tiles = tile_set.get("Tiles") or {}
    if not tiles:
        return None
    levels = sorted({int(k.split("/")[0]) for k in tiles})
    key = next(k for k in tiles if k.startswith(f"{levels[-1]}/"))
    raw = cl.read_block(tiles[key]["Start"], tiles[key]["End"])
    img = Image.open(io.BytesIO(raw))
    arr = np.asarray(img)
    return {
        "key": key, "format": img.format, "mode": img.mode, "size": img.size,
        "dtype": str(arr.dtype), "shape": list(arr.shape),
        "levels": [levels[0], levels[-1]], "n_tiles": len(tiles),
    }


def survey(path):
    cl = Cloupe(path, load_csr=False)
    fmt = check_format_version(cl)
    ib = cl.index_block
    m = cl.matrices[0] if cl.matrices else {}
    barcodes = list(m.get("Barcodes", []))
    feature_ids = list(m.get("FeatureIds", []))
    synthetic = [f for f in feature_ids if f.startswith(("type_sum_", "genome_sum_"))]
    out = {
        "file": os.path.basename(path),
        "size_gb": round(os.path.getsize(path) / 1e9, 3),
        "format_versions": fmt["versions"],
        "version_guard": "accepted" if not fmt["warnings"] else "refused",
        "version_warnings": fmt["warnings"],
        "provenance": read_provenance(cl),
        "sections_populated": sorted(k for k, v in ib.items() if isinstance(v, list) and v),
        "n_matrices": len(cl.matrices),
        "n_barcodes": len(barcodes),
        "n_features": len(feature_ids) - len(synthetic),
        "synthetic_rows": synthetic,
        "feature_type_rows": [f.replace("type_sum_", "") for f in synthetic if f.startswith("type_sum_")],
        "barcode_style": barcode_style(barcodes),
        "barcode_suffixes": suffixes(barcodes),
        "projections": [
            {"name": p["Name"], "dims": p.get("Dims"), "mpp": p.get("MicronsPerPixel")}
            for p in ib.get("Projections", [])
        ],
        "has_cellsegs": bool(ib.get("CellSegs")),
        "n_tile_sets": len(ib.get("SpatialImageTiles") or []),
        "tile_sets": [],
        "spatial_images": len(ib.get("SpatialImages") or []),
        "clusterings": [c.get("Name") for c in ib.get("Clusterings", [])],
        "user_celltracks": [c.get("Name") for c in (cl.next_index_block or {}).get("CellTracks", [])],
    }
    for ts in ib.get("SpatialImageTiles") or []:
        info = {k: ts.get(k) for k in ("Name", "Dims", "TileSize", "TileOverlap", "Format")}
        info["sample_tile"] = sample_tile(cl, ts)
        out["tile_sets"].append(info)
    return out


def main(argv):
    paths = [a for a in argv if not a.startswith("--")]
    json_out = None
    if "--json" in argv:
        json_out = argv[argv.index("--json") + 1]
        paths = [p for p in paths if p != json_out]
    results = []
    for p in paths:
        try:
            r = survey(p)
        except Exception as exc:  # report, don't stop the survey
            r = {"file": os.path.basename(p), "error": f"{type(exc).__name__}: {exc}"}
        results.append(r)
        print(json.dumps(r, indent=1, default=str))
    if json_out:
        with open(json_out, "w") as f:
            json.dump(results, f, indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv[1:])
