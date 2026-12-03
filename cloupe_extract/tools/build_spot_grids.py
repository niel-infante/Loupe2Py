"""Build the 55 um Visium spot-grid tables shipped in cloupe_extract/data/.

    python cloupe_extract/tools/build_spot_grids.py <data dir>

Standard 55 um Visium barcodes (16-mers) do not encode their grid position,
but each slide type uses one fixed barcode -> (array_row, array_col) layout:
on the public samples, two Visium v1 slides agree on all 4,992 spots, two
CytAssist 6.5 mm "Visium V4" slides agree on all 4,992, three CytAssist 11 mm
(V5) slides agree on all 14,336, and no two types share a barcode (see
improvements/standard-visium-55um.md). Every Space Ranger tissue_positions
file lists all spots of the capture area, in tissue or not, so one public
dataset per slide type gives the whole table.

Each table is built from ONE public sample (CC BY 4.0, 10x Genomics); the
other sample of the same type is kept back to validate it
(tests/test_integration_spots.py, paper Table S1), so the validation is not
circular. Output, per slide type:
  data/visium_spot_grid_<type>.tsv.gz   barcode (16-mer), array_row, array_col
  data/visium_spot_grids.json           provenance: source dataset, URL,
                                         Space Ranger version, chemistry, checksum
"""
import csv
import gzip
import hashlib
import io
import json
import os
import sys

import h5py

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "src", "cloupe_extract", "data")
CDN = "https://cf.10xgenomics.com/samples/spatial-exp"

SOURCES = {
    # slide type: (public sample used to build it, Space Ranger version, held-out sample)
    "v1": ("V1_Adult_Mouse_Brain", "1.1.0", "Visium_FFPE_Mouse_Brain_IF"),
    "v4": ("CytAssist_FFPE_Human_Breast_Cancer", "2.0.0", "CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer"),
    # 11 mm CytAssist (V5 slides): 14,336 spots, 128 x 224. Three public samples
    # (Kidney, Lung Cancer, Ovarian Carcinoma) agree on every spot.
    "v5": ("CytAssist_11mm_FFPE_Human_Kidney", "2.0.1", "CytAssist_11mm_FFPE_Human_Lung_Cancer"),
}


def read_positions(spatial_dir):
    """All spots of a tissue_positions file: [(barcode16, row, col)]."""
    for name, header in (("tissue_positions.csv", True), ("tissue_positions_list.csv", False)):
        path = os.path.join(spatial_dir, name)
        if os.path.exists(path):
            with open(path, newline="") as f:
                rows = list(csv.reader(f))
            if header:
                rows = rows[1:]
            return [(r[0].split("-")[0], int(r[2]), int(r[3])) for r in rows]
    raise FileNotFoundError(f"no tissue_positions file in {spatial_dir}")


def main(data):
    os.makedirs(OUT, exist_ok=True)
    meta = {}
    for slide, (sample, sr, held_out) in SOURCES.items():
        base = os.path.join(data, "phase4", sample)
        spots = sorted(read_positions(os.path.join(base, "official", "spatial")))
        assert len({b for b, _, _ in spots}) == len(spots), "duplicate barcode"
        with h5py.File(os.path.join(base, f"{sample}_filtered_feature_bc_matrix.h5"), "r") as f:
            chem = f.attrs["chemistry_description"]
            chem = chem.decode() if isinstance(chem, bytes) else str(chem)
        buf = io.StringIO()
        buf.write("barcode\tarray_row\tarray_col\n")
        for b, r, c in spots:
            buf.write(f"{b}\t{r}\t{c}\n")
        text = buf.getvalue().encode()
        fname = f"visium_spot_grid_{slide}.tsv.gz"
        with gzip.GzipFile(os.path.join(OUT, fname), "wb", mtime=0) as g:   # reproducible bytes
            g.write(text)
        meta[slide] = {
            "file": fname, "chemistry_description": chem, "n_spots": len(spots),
            "rows": [min(r for _, r, _ in spots), max(r for _, r, _ in spots)],
            "cols": [min(c for _, _, c in spots), max(c for _, _, c in spots)],
            "source_dataset": sample, "spaceranger": sr,
            "source_file": f"{CDN}/{sr}/{sample}/{sample}_spatial.tar.gz (spatial/tissue_positions*.csv)",
            "license": "CC BY 4.0, 10x Genomics",
            "held_out_for_validation": held_out,
            "sha256_uncompressed": hashlib.sha256(text).hexdigest(),
        }
        print(f"{slide}: {len(spots):,} spots from {sample} ({chem})")
    with open(os.path.join(OUT, "visium_spot_grids.json"), "w") as f:
        json.dump(meta, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main(sys.argv[1])
