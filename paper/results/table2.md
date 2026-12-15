**Table 2.** Input size, load time and peak memory: Loupe2R/Loupe2Py reading a .cloupe file vs. standard readers of the Space Ranger output for the same run.

| Sample | Language | Input | Reader | Returns | Files read | Input (GB) | Load (s) | Process wall (s) | Peak memory (GB) |
|---|---|---|---|---|---|---|---|---|---|
| Human Colorectal Cancer FFPE (Visium HD, 8 µm bins) | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat()` | counts, positions, image, analysis | 1 | 7.67 | 31.6 | 34.2 | 5.73 |
|  | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat(include_image = FALSE)` | counts, positions, analysis | 1 | 7.67 | 20.3 | 23.1 | 4.97 |
|  | R | Space Ranger files | Seurat `Load10X_Spatial(bin.size = 8)` | counts, positions, image | 4 | 0.31 | 34.8 | 37.3 | 10.41 |
|  | R | Space Ranger files | Seurat `Read10X_h5()` + `CreateSeuratObject()` | counts only | 1 | 0.30 | 29.4 | 32.1 | 10.19 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata()` | counts, positions, image, analysis | 1 | 7.67 | 14.2 | 15.1 | 5.57 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata(include_image=False)` | counts, positions, analysis | 1 | 7.67 | 6.5 | 7.1 | 3.95 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_spatialdata()` | counts, positions, image, analysis | 1 | 7.67 | 8.0 | 8.8 | 4.20 |
|  | Python | Space Ranger files | scanpy `read_10x_h5()` + positions | counts, positions | 2 | 0.31 | 10.9 | 11.6 | 5.49 |
|  | Python | Space Ranger files | spatialdata-io `visium_hd(bin_size=8)` | counts, positions, image | 6 | 1.13 | 13.1 | 13.9 | 3.83 |
| Human Kidney FFPE (Visium HD, cell segmentation) | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat()` | counts, positions, image, analysis, polygons | 1 | 3.26 | 16.4 | 18.9 | 1.67 |
|  | R | .cloupe (ours) | Loupe2R `cloupe_to_seurat(include_image = FALSE)` | counts, positions, analysis, polygons | 1 | 3.26 | 12.1 | 14.6 | 1.37 |
|  | R | Space Ranger files | Seurat `Load10X_Spatial(bin.size = "polygons")` | counts, positions, image, polygons | 4 | 0.14 | 19.7 | 21.9 | 2.17 |
|  | R | Space Ranger files | Seurat `Read10X_h5()` + `CreateSeuratObject()` | counts only | 1 | 0.06 | 5.2 | 7.4 | 1.64 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata()` | counts, positions, image, analysis | 1 | 3.26 | 6.3 | 7.1 | 1.58 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_anndata(include_image=False)` | counts, positions, analysis | 1 | 3.26 | 3.2 | 3.8 | 1.14 |
|  | Python | .cloupe (ours) | loupe2py `cloupe_to_spatialdata()` | counts, positions, image, analysis, polygons | 1 | 3.26 | 3.8 | 4.3 | 1.26 |
|  | Python | Space Ranger files | scanpy `read_10x_h5()` | counts | 1 | 0.06 | 3.3 | 3.9 | 1.29 |
|  | Python | Space Ranger files | spatialdata-io `visium_hd(load_segmentations_only=True)` | counts, positions, image, polygons | 6 | 0.70 | 8.1 | 8.8 | 1.45 |

Input: ".cloupe (ours)" rows test Loupe2R/Loupe2Py, which read the single .cloupe file; "Space Ranger files" rows are standard readers of Space Ranger's output files for the same run, shown for comparison. Files read and Input (GB): the files each reader opens, and their total size (for spatialdata-io this includes `*_feature_slice.h5`, which it requires). For context, 10x distributes the Space Ranger output as Human Colorectal Cancer FFPE: binned_outputs.tar.gz (2, 8 and 16 µm bins), 15.91 GB; Human Kidney FFPE: segmented_outputs.tar.gz, 3.91 GB. Load: the reader call alone, timed inside the process. Process wall: the whole process, including starting R or Python and loading packages. Peak memory: the process's peak memory footprint from `/usr/bin/time -l`. All values are medians of 3 runs, interleaved across readers, with a warm file cache. squidpy's `read.visium()` is not included because it cannot read Visium HD's `tissue_positions.parquet`.

Machine: date: 2026-12-15T16:21:25Z; cpu: Apple M1 Pro; memory_bytes: 34359738368; os: macOS 26.6.2
