**Table 2.** Input size, load time and peak memory: Loupe2R/Loupe2Py reading a .cloupe file vs. standard readers of the Space Ranger output for the same run.

| Sample | Language | Input | Reader | Returns | Files read | Input (GB) | Load (s) | Process wall (s) | Peak memory (GB) |
|---|---|---|---|---|---|---|---|---|---|
| Human Colorectal Cancer FFPE (Visium HD, 8 µm bins) | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat()` | counts, positions, image, analysis | 1 | 7.67 | 28.6 | 31.0 | 5.69 |
|  | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat(include_image = FALSE)` | counts, positions, analysis | 1 | 7.67 | 17.6 | 20.1 | 4.97 |
|  | R | Space Ranger files | Seurat `Load10X_Spatial(bin.size = 8)` | counts, positions, image | 4 | 0.31 | 33.6 | 35.9 | 10.42 |
|  | R | Space Ranger files | Seurat `Read10X_h5()` + `CreateSeuratObject()` | counts only | 1 | 0.30 | 25.9 | 28.4 | 10.20 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata()` | counts, positions, image, analysis | 1 | 7.67 | 13.5 | 14.2 | 5.57 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata(include_image=False)` | counts, positions, analysis | 1 | 7.67 | 6.1 | 6.7 | 3.93 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_spatialdata()` | counts, positions, image, analysis | 1 | 7.67 | 7.7 | 8.4 | 4.15 |
|  | Python | Space Ranger files | scanpy `read_10x_h5()` + positions | counts, positions | 2 | 0.31 | 11.2 | 11.9 | 5.48 |
|  | Python | Space Ranger files | spatialdata-io `visium_hd(bin_size=8)` | counts, positions, image | 6 | 1.13 | 12.6 | 13.4 | 3.84 |
| Human Kidney FFPE (Visium HD, cell segmentation) | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat()` | counts, positions, image, analysis, polygons | 1 | 3.26 | 18.8 | 21.2 | 1.47 |
|  | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat(include_image = FALSE)` | counts, positions, analysis, polygons | 1 | 3.26 | 16.7 | 19.2 | 1.38 |
|  | R | Space Ranger files | Seurat `Load10X_Spatial(bin.size = "polygons")` | counts, positions, image, polygons | 4 | 0.14 | 19.3 | 21.7 | 1.75 |
|  | R | Space Ranger files | Seurat `Read10X_h5()` + `CreateSeuratObject()` | counts only | 1 | 0.06 | 5.1 | 7.2 | 1.64 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata()` | counts, positions, image, analysis | 1 | 3.26 | 4.1 | 4.8 | 1.26 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata(include_image=False)` | counts, positions, analysis | 1 | 3.26 | 3.0 | 3.4 | 1.14 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_spatialdata()` | counts, positions, image, analysis, polygons | 1 | 3.26 | 3.7 | 4.2 | 1.28 |
|  | Python | Space Ranger files | scanpy `read_10x_h5()` | counts | 1 | 0.06 | 3.3 | 3.8 | 1.30 |
|  | Python | Space Ranger files | spatialdata-io `visium_hd(load_segmentations_only=True)` | counts, positions, image, polygons | 6 | 0.70 | 8.1 | 8.8 | 1.45 |

Input: ".cloupe (ours)" rows test Loupe2R/Loupe2Py, which read the single .cloupe file; "Space Ranger files" rows are standard readers of Space Ranger's output files for the same run, shown for comparison. Files read and Input (GB): the files each reader opens, and their total size (for spatialdata-io this includes `*_feature_slice.h5`, which it requires). For context, 10x distributes the Space Ranger output as Human Colorectal Cancer FFPE: binned_outputs.tar.gz (2, 8 and 16 µm bins), 15.91 GB; Human Kidney FFPE: segmented_outputs.tar.gz, 3.91 GB. Load: the reader call alone, timed inside the process. Process wall: the whole process, including starting R or Python and loading packages. Peak memory: the process's peak memory footprint from `/usr/bin/time -l`. All values are medians of 3 runs, interleaved across readers, with a warm file cache. squidpy's `read.visium()` is not included because it cannot read Visium HD's `tissue_positions.parquet`.

Machine: date: 2026-12-01T17:29:23Z; cpu: Apple M1 Pro; memory_bytes: 34359738368; os: macOS 26.6.2
