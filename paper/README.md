# Reproduction package: Loupe2R / Loupe2Py paper

Every table and figure in the paper is made by a script in this directory, from public
10x Genomics datasets (CC BY 4.0). `run_all.sh` downloads the data, checks it, and
regenerates everything.

```bash
# Python env with the tools and the comparison readers
pip install "loupe2py[spatialdata] @ git+https://github.com/niel-infante/Loupe2Py.git"
pip install scanpy spatialdata-io tifffile zarr h5py pyarrow shapely matplotlib
# R: Loupe2R (see its README), Seurat >= 5.3, arrow, sf, hdf5r, jsonlite

export PYTHON=$(which python) RETICULATE_PYTHON=$(which python)
export LOUPE_PAPER_DATA=/path/with/75GB/free      # default: paper/data
paper/run_all.sh                                   # SKIP_BENCHMARK=1 to skip Table 2 and the image benchmark
```

## What makes what

| Output | Script | Inputs | Time* |
|---|---|---|---|
| `results/table1.md`, `.tsv` (Table 1) | `table1_concordance.py` → `table1_python.json`; `table1_concordance.R` → `table1_r.json`; `table1_render.py` | CRC, Kidney | ~10 min |
| `results/table2.md`, `.tsv`, `table2_raw.tsv` (Table 2) | `table2_benchmark.sh` (runs `bench/bench_py.py`, `bench/bench_r.R`); `table2_render.py` | CRC, Kidney | ~1 h |
| `results/tableS1.md`, `.tsv`, `.json` (Supplementary Table S1) | `tableS1_support_matrix.py` (uses `survey_cloupe.py`, `concordance_check.py`, `registration_check.py`) | all samples | ~10 min |
| `results/image_benchmark.md`, `.tsv`, `image_benchmark_raw.tsv` (full-resolution image cost, Results text) | `image_benchmark.sh` (runs `bench/bench_image.py`); `image_benchmark_render.py` | CRC, Kidney | ~6 min |
| `figures/figure1.png`, `.pdf`; `results/figure1.json` | `figure1.py` | CRC + source image | ~30 s |
| `figures/figure2.png`, `.pdf`; `results/figure2.json` | `figure2.py` | CRC | ~1 min |
| `figures/figure3.png`, `.pdf` (Table 2 as grouped bars) | `figure3.py` | `results/table2_raw.tsv` | seconds |
| `figures/figure3_dumbbell.png`, `_linear.png` (alternatives: dumbbell, log / linear axis) | `figure3_dumbbell.py [--linear]` | `results/table2_raw.tsv` | seconds |
| `env/python-packages.txt`, `env/R-sessionInfo.txt` | `env/capture.sh` | — | seconds |

\* On the machine below, data already downloaded.

Shared pieces: `common.py` (data paths and readers of the official files), `samples.json`
(the two Table 1/2 samples, also read by the R scripts), `image_identity.py` (native image
vs. source image, every pixel), `registration_check.py` (downsampled image vs. Space Ranger's
hires image).

## Data

`datasets.tsv` lists every file: URL on 10x's CDN, destination, size and SHA-256.
`00_download.sh [table1|tableS1|stress|all]` fetches them (resumable), verifies every
checksum, and extracts the parts of each Space Ranger output the scripts read (member lists in
`data_members/`).

| Group | Samples | Size |
|---|---|---|
| `table1` | Human Colorectal Cancer FFPE (8 µm bins), Human Kidney FFPE (cell segmentation), Space Ranger 4.0.1: `.cloupe` files, the Space Ranger outputs and the source microscope images | ~48 GB |
| `tableS1` | Visium HD 3′ Mouse Ovary (bins + cells; SR 4.1.0), Visium HD Human Breast Cancer FFPE with 16-bit IF (SR 3.1.2), and six 55 µm samples (Visium v1 Mouse Brain, v1 FFPE Mouse Brain IF, CytAssist Human Breast Cancer, CytAssist gene + protein, CytAssist 11 mm Human Kidney and Human Lung Cancer) | ~22 GB |
| `stress` | Visium HD 11 mm Human Colon Cancer Fresh Frozen, 1.3 M cells (SR 4.1.0) | 9.5 GB |

Layout under `$LOUPE_PAPER_DATA`: `crc_dataset/` and `kidney_cellseg/official/` are
Space Ranger `outs/`-style directories (what `Load10X_Spatial()` and
`spatialdata_io.visium_hd()` read), `downloads/` holds the archives and source images, and
`phase4/<sample>/` holds the Table S1 samples with their outputs in `official/`.

## Notes

- **What is compared.** Table 1 compares what users get from the default calls of
  each front end (`cloupe_to_anndata()`, `cloupe_to_spatialdata()`, `cloupe_to_seurat()`)
  against the official output, which is read independently.
  - **Python side:** h5py, pandas, json and shapely.
  - **R side:** `Read10X_h5`, arrow and sf.
  - **Shared image code:** image results are measured once, because both front ends use the
    same image code.
- **Table 2 timings** are medians of 3 runs, interleaved across readers. Other memory-heavy jobs
  on the machine slow the large reads; run it on an idle machine.
- **User annotations** (Loupe Browser cell tracks) are the one Table 1 row not yet filled.
  It needs a `.cloupe` annotated in Loupe Browser, plus Loupe Browser's own CSV export of
  those tracks.
- **Machine used for the paper:** Apple M1 Pro, 32 GB, macOS 26. Software versions are in
  `env/`.
