**Table 1.** Concordance of Loupe2Py and Loupe2R output with official Space Ranger output for the same run.

| Metric | Human Colorectal Cancer FFPE<br>Visium HD, 8 µm bins<br>`Visium_HD_Human_Colon_Cancer`, Space Ranger 4.0.1 | Human Kidney FFPE<br>Visium HD, cell segmentation<br>`Visium_HD_Human_Kidney_FFPE`, Space Ranger 4.0.1 |
|---|---|---|
| Barcodes | 516,880 of 516,880; identical set (both) | 148,056 of 148,056; identical set (both) |
| Features | 18,132; identical, same order (both) | 18,132; identical, same order (both) |
| Count matrix: differing entries | 0 of 9,372,068,160 (both) | 0 of 2,684,551,392 (both) |
| Nonzero entries; total counts | 216,144,561 = 216,144,561; 270,335,193 = 270,335,193 (both) | 43,789,534 = 43,789,534; 54,151,874 = 54,151,874 (both) |
| Grid indices (array_row / array_col) | 516,880 / 516,880 of 516,880 exact; by construction (both) | n/a (cells have no grid) (both) |
| Positions: max |Δ| | 0 px (0 µm), 516,880 compared (both) | 3.3e-11 px (9.0e-12 µm), 148,056 compared (both) |
| Scale factors: relative difference | spot diameter 0, µm/px 0 (Python; not stored by Seurat), bin size 0 | µm/px 0 (Python; not stored by Seurat) |
| Clusterings (graph-based, k-means K=2–10) | 10 of 10 identical; 517 unlabelled = Space Ranger's omissions (both) | 10 of 10 identical; 1 unlabelled = Space Ranger's omissions (both) |
| UMAP | max |Δ| 1.8e-15; 517 NaN = official omissions (both) | max |Δ| 1.8e-15; 1 NaN = official omissions (both) |
| Cell polygons | n/a (binned) (both) | 148,056 of 148,056 vertex-identical (5 official polygons are cells outside the filtered matrix) (both) |
| User annotations (Loupe Browser cell tracks) | pending | pending |
| Native image vs source image: differing pixels | 0 of 3,667,685,000 (75,250 × 48,740) | 0 of 1,437,623,326 (32,674 × 43,999) |
| Downsampled image vs Space Ranger hires: max offset | 3.64 px (1.00 µm; 0.29 px of the hires image) | 1.82 px (0.50 µm; 0.25 px of the hires image) |

Both front ends were run with default arguments: loupe2py `cloupe_to_anndata()` (polygons from
`cloupe_to_spatialdata()`) and Loupe2R `cloupe_to_seurat()`. Each was compared with the official
Space Ranger output of the same run, read independently: the 10x HDF5 matrix (h5py, int64 /
`Seurat::Read10X_h5`), `tissue_positions.parquet` (pandas / arrow), `cell_segmentations.geojson`
(json + shapely / sf + GEOS), and `analysis/` CSVs. "Both" means Python and R gave the same value.
**Barcodes, features:** set equality with the official filtered matrix; features also in the same
order. **Count matrix:** entries that differ, over every barcode × feature after aligning by
barcode and feature ID. **Grid indices:** `array_row`/`array_col` equal to the official ones;
exact by construction, since they are parsed from the bin barcode. **Positions:** max |Δ| of
`pxl_row`/`pxl_col` in full-resolution pixels (µm). For cells, the position is the polygon
centroid, compared with an independent centroid of the official polygon; differences are
floating-point round-off. **Scale factors:** relative difference from `scalefactors_json.json`.
**Clusterings:** Space Ranger graph-based and k-means (K = 2–10) clusterings with identical
partition and labels. Barcodes Space Ranger excluded from secondary analysis carry no label,
matching their absence from its CSVs. **UMAP:** max |Δ| from `projection.csv`; the CSV is decimal
text, so ~1e-15 is round-off. Barcodes with NaN coordinates are exactly those absent from the CSV.
**Cell polygons:** cells whose vertex arrays equal the official polygon's exactly.
**Native image:** every pixel of the full-resolution image reconstructed from the .cloupe tile
pyramid, compared with the source microscope image given to Space Ranger (the `.btf` 10x
publishes with each dataset). **Downsampled image:** the image reconstructed at Space Ranger's hires scale from the .cloupe
pyramid's coarser levels, against `tissue_hires_image.png`: max phase-correlation offset over a
3 × 3 grid of 192 px patches across the capture area, in full-resolution pixels (µm), and in
pixels of the hires image. Both are resampled copies of the same source image; residual offsets
come from the pyramid's coarse levels, which in some files depart from exact 2× halving by up to
about one level pixel. Both image rows are measured once
because both front ends use the same image code.

Software: loupe2py 0.4.0, cloupe_extract 0.3.0, anndata 0.12.19, spatialdata 0.7.3; Loupe2R 0.7.0, Seurat 5.6.0
