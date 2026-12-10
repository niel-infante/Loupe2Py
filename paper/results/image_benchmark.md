| Sample | Image | Pixels | µm per pixel | Time (s) | Peak memory (GB) | As R double array (GB) | Runs |
|---|---|---|---|---|---|---|---|
| Human Colorectal Cancer FFPE | Default, 2 µm per pixel | 10,298 × 6,670 | 2.00 | 6.6 | 2.01 | 1.6 | 1 |
| Human Colorectal Cancer FFPE | 1 mm × 1 mm window, native resolution | 3,654 × 3,654 | 0.27 | 0.5 | 0.34 | 0.3 | 1 |
| Human Colorectal Cancer FFPE | Whole image, native resolution | 75,250 × 48,740 (3.67 Gpx) | 0.27 | 267.4 | 37.90 | 88.0 | 1 |
| Human Kidney FFPE | Default, 2 µm per pixel | 4,475 × 6,026 | 2.00 | 3.0 | 0.82 | 0.6 | 1 |
| Human Kidney FFPE | 1 mm × 1 mm window, native resolution | 3,651 × 3,651 | 0.27 | 0.4 | 0.28 | 0.3 | 1 |
| Human Kidney FFPE | Whole image, native resolution | 32,674 × 43,999 (1.44 Gpx) | 0.27 | 48.8 | 15.27 | 34.5 | 1 |

Reconstructing the tissue image from the `.cloupe` alone (no count matrix), in Python, as `read_cloupe()` does. Time is the reconstruction inside the process; peak memory is the whole process's peak footprint (`/usr/bin/time -l`). The last column is computed, not measured: the same image as an R double-precision array, as `cloupe_to_seurat()` passes it to Seurat.
