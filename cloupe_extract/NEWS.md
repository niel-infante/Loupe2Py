# cloupe_extract (development version)

Work for the JBT manuscript revision; see `../improvements/paper-revision-roadmap.md`. The release number is decided at release time.

## Image resolution in microns per pixel (breaking; 2026-12-10)

- **`px_per_bin` is replaced by `um_per_px` (default 2.0) in `read_cloupe()`, `extract_cloupe()` and `estimate_image_memory()`; the CLI flag is `--um-per-px`.** The default image is now 2 µm per pixel for every layout, from the file's own `MicronsPerPixel` (new `_mpp_from_index()`). `px_per_bin` counted pixels per bin of the file, so the same default of 4 meant different resolutions:
  - Visium HD 8 µm bins: 2 µm/px, unchanged (CRC: still 10,298 × 6,670 px).
  - Cell segmentation (a nominal 10 µm cell): 2.5 µm/px, now 2.0 (Kidney: 3,580 × 4,821 → 4,475 × 6,026 px).
  - 55 µm spots: ~16 µm/px, coarser than Space Ranger's own hires image (4.3–5.7 µm/px), now 2.0 (V1 Mouse Brain: 505 × 526 → 4,103 × 4,272 px).
- `target_image_size(img_dims, mpp, um_per_px)` takes the native microns per pixel instead of a bin size; `estimate_image_memory()` results are keyed `um_per_px`. `spot_diameter_fullres` is unchanged.

## Standard Visium (55 µm spots) supported (roadmap Phase 4 follow-up, 2026-12-03)

- **55 µm v1, CytAssist 6.5 mm (V4) and CytAssist 11 mm (V5) files now read by default, grid indices included**, which covers every standard Visium slide type. Standard barcodes don't encode the spot grid, but each slide type has one fixed barcode → (array_row, array_col) layout. On the public samples, two v1 slides agree on all 4,992 spots, as do two V4 slides, and the two types share no barcode.
  - **The tables:** new `data/visium_spot_grid_{v1,v4,v5}.tsv.gz` (~190 KB total) list every spot of each type (4,992 on 6.5 mm slides, 14,336 on 11 mm). Three public 11 mm samples agree on all 14,336 spots. Each is built by `tools/build_spot_grids.py` from ONE public Space Ranger `tissue_positions` file (CC BY 4.0; provenance in `data/visium_spot_grids.json`), and the other sample of the type is held out to validate it.
  - **Reading:** `identify_spot_slide()` assigns a slide type only if every barcode is on it, and `format_info["spot_slide"]` records it. Spot files from other slide types are still refused (`UnsupportedLayoutError`), and `layout_check=False` reads them with the grid left at 0.
  - **Validated:** all four public 55 µm samples (Space Ranger 1.1.0–2.1.0) are now exact against Space Ranger on everything, including the grid. Their format versions (container 4.1.0/5.1.0/6.2.0/6.4.0/6.5.0, matrix 3.0.0) were added to the tested set.
- `bin_size_um` is `None` for spots: they are not bins, and Space Ranger records no bin size for them.

## Found while building the paper's tables (roadmap Phase 5)

- **Downsampled images were stretched by up to one pyramid level pixel.** A Deep Zoom level is ceil(native / 2^k) pixels wide, so its last pixel covers only part of 2^k native pixels, and a region is rounded outward to whole level pixels. `stitch_tiles()` resized that whole canvas to the target, which stretched those fractions across the image: up to 8.9 native px at the far edge of a public CytAssist image at Space Ranger's hires scale. Cropped regions could also shift by up to 2^k − 1 native px. It now resizes exactly the region's extent in the level's grid (PIL `resize(box=)`); new tests place a feature near the far edge and inside an off-grid region. Native-resolution reads were never affected: the native image is pixel-identical to the source image given to Space Ranger (0 of 3.67 billion pixels differ on CRC, 0 of 1.44 billion on Kidney). Some files' coarser levels depart from exact halving by up to about one level pixel themselves (CRC, the 11 mm file; Kidney and Mouse Ovary are exact), so a downsampled image can stay that far off. That is less than one output pixel.
- **`bin_size_um` is now exact** for Visium HD bins, read from the barcode (`s_008um_...` → 8.0) as Space Ranger's `scalefactors_json.json` records it. It was microns-per-pixel × bin pixels, 7.999999999999999 on CRC, so a test like `bin_size_um == 8` failed.

## Large files: memory bounded by the result (roadmap Phase 4 stress test)

- **The count matrix is streamed into its final form.** Reviewer 1's 11 mm Visium HD file (773 M nonzero counts, 1.3 M cells) took 46 min to read on a 32 GB laptop, against an estimate of under 3 min. Reading the matrix whole and then converting it peaked at ~26 bytes per nonzero: uint64 indices, float64 values, an int32 copy and a CSR → CSC copy, ~14 GB in total, and the machine swapped. New `_matrix.read_counts_csc()` makes two passes over the compressed blocks straight into the int32 CSC result: one to count each barcode's nonzeros, one to check, transpose and place each chunk. Peak memory is about the result itself, 8 bytes per nonzero. On CRC (217 M nonzeros) the matrix reads in 10 s at a 2.8 GB process peak, with arrays identical to the old path. All nine validation files are still exact against Space Ranger. `read_cloupe()` now reads the 11 mm file in 49 s at an 8.3 GB peak; the matrix step alone ranged from 32 to 58 s across runs, depending on what else was holding memory.
- **Format finding: compressed array blocks are BGZF with a member index.** Each block is a run of 64 KiB gzip members with an uncompressed `Index` of member offsets. Members are now decompressed in parallel threads, and every member's size is checked. An index of unexpected shape falls back to sequential decoding. See `CLAUDE.md`, "Count-matrix blocks".
- **Cell outlines are parsed without a Python object per vertex.** `json.loads` of the cell-segmentation GeoJSON cost ~6 KB per cell (0.9 GB on Kidney, ~8 GB projected for 1.3 M cells). Space Ranger's GeoJSON is completely regular, so a regex now finds each ring and one `np.fromstring` call parses all coordinates. The result is bit-identical to `json.loads` on Kidney and Mouse Ovary, Kidney's parse drops from 2.8 s to 1.0 s, and transient memory from 0.84 to 0.17 GB. Anything irregular (holes, MultiPolygons, 3-D vertices, other key layouts) still goes through `json.loads`.
- **The up-front estimate now includes memory**, and a warning is printed (even with `verbose=False`) when it exceeds 75% of the machine's RAM, the point where the time estimate stops meaning anything. New `read_cloupe(extra_bytes_per_nonzero=, extra_bytes_per_cell=)` lets the front ends include their own copy of the counts and of the cell polygons.
- Explicit zeros in the matrix are dropped, so nonzeros per barcode = features detected. Space Ranger writes none; none were found in any file checked.

## Bug fixes found by testing more data types (roadmap Phase 4)

All of these were silent: no error, wrong output.

- **Multichannel fluorescence (IF) images were cut down to their first channel.** A multi-page IF TIFF is stored as one tile set per channel; `SpatialImages` marks them "fluorescent", and `SpatialImageSettings` holds Loupe's display colour and channel name. Only `SpatialImageTiles[0]` was read. New `image_channels()` joins the three sections. New `stitch_image()` returns the additive colour composite Loupe Browser shows, which is also what Space Ranger's own `tissue_hires_image.png` is: per plane r ≈ 0.98 (8-bit, Visium_FFPE_Mouse_Brain_IF) and r ≥ 0.998 (16-bit, Visium_HD_Human_Breast_Cancer_FFPE). `read_cloupe()` uses it, and `format_info["image_channels"]` lists names and colours.
- **16-bit fluorescence tiles were clipped at 255.** `stitch_tiles()` now stitches `I;16` tiles at full depth into a float (mode "F") canvas. `stitch_image()` maps each channel linearly from 0 to its maximum, Space Ranger's own rule (measured: 255-point within ~5% of each channel's maximum). `TileReader.read_tile()` returns 16-bit tiles as uint16, and the new `TileReader.dtype` reports which kind a reader returns.
- **Feature types were always "Gene Expression".** They now come from the matrix's own `FeatureTypeOffsets` table (`read_feature_types()`), so antibody-capture features are labelled "Antibody Capture". The table's "…Sum" categories define the synthetic total rows, which caught a third kind, **`normalized_sum_TRUE`/`normalized_sum_FALSE`** (Space Ranger 2.1.0 antibody files). The name-prefix rule missed these and kept them as two fake features. The prefix rule remains as a fallback.
- **Two projections with the same name collapsed into one** (antibody files carry two `antibody_capture_2-d`). The second is now kept as `antibody_capture_2-d_2`.

## New: layout check

- **`detect_layout()`** classifies a file: `visium_hd_bins`, `visium_hd_cells`, `visium_spots` (standard 55 µm Visium), `multi_library` (spaceranger aggr), `non_spatial`, or `unknown`. `read_cloupe()` records it as `format_info["layout"]`. By default it refuses the two layouts not yet handled correctly, raising **`UnsupportedLayoutError`**; `layout_check=False` overrides.
  - **Multi-library (aggr):** only one image and one spatial frame are read.
  - **55 µm spots:** standard Visium barcodes don't encode their grid position. On three public samples (Space Ranger 1.1.0–2.1.0) everything else matched Space Ranger exactly: matrix, positions, spot size, UMAP, clusterings.

  Read with `layout_check=False`, 55 µm `array_row`/`array_col` are left at 0. Previously they were mis-rounded by the spot diameter.

## Validation

- **Space Ranger 3.1.2** (HD, 16-bit IF) and **Visium HD 3′** (binned and cell segmentation, Space Ranger 4.1.0): every check exact against official outputs. Full matrices (0 differing entries; 12.0 billion compared for the IF sample), positions, array indices, spot size, UMAP and its omissions, 10/10 clusterings. See the roadmap's Phase 4 support matrix.

## New features: cell polygons and lazy tiles

- **`read_cloupe(..., include_boundaries=True)` returns the cell-segmentation polygons** as `CloupeData.cell_boundaries`, a new `CellBoundaries`: ragged arrays `barcode_index`, `offsets`, `x`, `y`, one closed exterior ring per cell. They come from the same single GeoJSON parse that gives the centroids. On the public Kidney sample all 148,056 polygons are vertex-for-vertex identical to Space Ranger's own `cell_segmentations.geojson`. `extract_cloupe()` writes them as `cell_boundaries.csv.gz` (barcode, x, y; one row per vertex). Requested by a JBT reviewer (comment 7).
- **Cell centroids are computed vectorised** over all polygons at once, relative to each ring's first vertex. They match shapely/GEOS centroids of the official polygons to 3e-11 px, and the positions step on Kidney dropped from 4.8 s to 3.2 s.
- **`TileReader`**: reads single tissue-image tiles on demand (Deep Zoom overlap stripped). It holds only the path and the tile index, so it is cheap and picklable; `loupe2py` builds its lazy full-resolution image on it.

## New features

- **`read_cloupe()`: the whole file, in memory, ~30x faster.** Returns a `CloupeData` (new `cloupe_extract.model`): CSC int32 count matrix, barcodes, features, full-precision positions, scale factors, uint8 tissue image, embeddings, the `in_secondary_analysis` flag, Space Ranger clusterings and Loupe Browser cell tracks as `Labels` (int codes + categories in the file's own order), and `format_info`. Both `loupe2py` and `Loupe2R` now build their objects from it directly instead of re-reading text files. On the public CRC sample (217 M nonzero counts, 516,880 bins) on an M1 Pro, `Loupe2R::cloupe_to_seurat()` without the image went from 664 s / 10.4 GB max RSS (24.3 GB peak footprint) to 33 s / 7.2 GB (10.7 GB). `loupe2py.cloupe_to_anndata()` takes 11 s / 5.2 GB without the image and 18 s / 5.5 GB with it. On the Kidney sample: 7 s in Python, 16 s in R. The result is checked against the official `filtered_feature_bc_matrix`: 0 of 9.37 billion matrix entries differ on CRC (0 of 2.68 billion on Kidney), and positions match `tissue_positions.parquet` exactly (max |difference| 0; they were previously rounded to 4 decimals). Requested by a JBT reviewer.
- **An up-front run-time estimate and per-step timings** replace the old "(may take several minutes)" message, which a JBT reviewer found far off on a large file. The estimate comes from cheap index metadata: the matrix's nonzero entries, barcodes, image tiles to decode, and cell polygons.
- **User cell tracks are decoded from the raw group keys.** A missing label is a real missing value instead of the string `"UNASSIGNED"`, and every label string is kept exactly as stored.

## Changes

- **`extract_cloupe()` is now `read_cloupe()` + `write_cloupe_data()`.** The files are a convenience export with full-precision numbers, properly quoted CSV (labels with commas, quotes or newlines survive) and empty fields for missing values. The matrix is gzipped at level 1 rather than 9. The file set is unchanged.
- **Vendored parser: two documented local modifications.** It now decodes the large arrays with `np.frombuffer` instead of `struct.unpack`; the latter built Python tuples of ~6.7 GB per 217M-element array. The three CSR arrays are now decompressed into one preallocated buffer each, through bounded `GzipFile.readinto()` calls; `GzipFile.read()` briefly held twice the output. The indices are loaded and narrowed to int32 before the values. Together these bring decoding one 1.7 GB array down to ~2.3 GB peak. It also no longer calls `logging.basicConfig(level=DEBUG)` on the root logger at import, which had switched on every other library's debug output in any program that imported this package.
- `estimate_image_memory()` no longer parses every cell polygon of a cell-segmentation file just to get a spot diameter.

## Bug fixes

- **Tissue image tiles were stitched one pixel too close together, shifting the image relative to the bins.** The `.cloupe` tile pyramid uses the Deep Zoom layout: each tile holds `TileSize` px of its own content plus `TileOverlap` px duplicated from each neighbor (on real files: 512 px tiles with a 1 px overlap, so tile 0_0 is 513 px and interior tiles 514 px). `stitch_tiles()` placed tiles `TileSize - TileOverlap` = 511 px apart instead of 512, so each tile landed one pixel up and left of the one before it. The error accumulated across the image and left the last columns and rows blank. Measured on the public CRC sample against the official `tissue_hires_image.png`, by phase correlation on a 3x3 grid across the capture area: the old reconstruction was offset by up to 116 native px (31.7 um, about 4 bins of 8 um), and its global Pearson r was 0.795, the 0.79 reported in the submitted manuscript. After the fix: max offset 0.7 px (0.2 um), r = 0.998. Reported by a JBT reviewer. Bin coordinates were always correct; only the image was misplaced. **Re-extract any tissue image produced by an earlier version.**
- **Barcodes Space Ranger excluded from secondary analysis were given real-looking UMAP coordinates of (0, 0) and an "Unassigned" cluster.** The `.cloupe` stores them with an all-zero embedding row and an out-of-range cluster key. On the public CRC sample these are exactly the 517 barcodes absent from the official `analysis/` outputs (UMAP and every clustering). They are now NaN in every embedding (new `get_embeddings()`) and have no cluster assignment (`read_clusterings()` returns `None`), and the file writer emits `NA` for both. Their counts and positions are unaffected. New `in_secondary_analysis()` derives the flag the downstream packages expose. Reported by a JBT reviewer.
- **Cell-segmentation cells with no position data were placed at (0, 0).** Never observed in a real file, but if a cell has neither a polygon nor a rect, its position is now NaN (with a printed warning) instead of a real-looking position at the image corner. This also fixed a related path: the rect fallback copied 0.0 in for barcodes it had no rects for either.

## New features

- **`stitch_tiles(region=(x0, y0, x1, y1))`** reconstructs just a rectangle of the image, given in native pixel coordinates, decoding only the tiles it intersects. A small window of a multi-billion-pixel image no longer needs the whole image in memory.
- **`read_provenance()`**: what the `.cloupe` records about its own origin (sample name, description, pipeline name, library types, source image file name), now written to `format_info.json` under `"provenance"`. Note that **the Space Ranger version is not recorded in `.cloupe` files**: the field exists but is empty in every file checked (Space Ranger 4.0.1 and 4.1.0), so it cannot be recovered from a `.cloupe` and must come from the run's own outputs.

# cloupe_extract 0.4.0

## New features

- **`estimate_image_memory(cloupe_path, px_per_bin=(None, 16.0, 8.0, 4.0, 2.0, 1.0))`**: scopes tissue-image memory cost across candidate `px_per_bin` resolutions without doing a real extraction. Opens the file with `load_csr=False` (skips the count matrix's `CSRValues`/`CSRPointers`/`CSRIndices` -- the only genuinely large arrays) and reads only the tile pyramid's index metadata, never actual pixel bytes -- confirmed directly on the real CRC validation file: 4.6s vs. `cloupe_to_seurat()`'s measured 667.7s full extraction, and reproduces that same run's real output dimensions (10,298×6,670 at the default `px_per_bin=4`) from the cheap path alone. Reports two numbers per resolution: `python_peak_gb` (this package's own Pillow-side peak) and `r_reload_peak_gb` (downstream in `Loupe2R`, modeling `png::readPNG()`'s double-precision expansion -- the tighter constraint in practice; see the 0.3.0 crash entry below). Both are formula-based approximations, not profiled measurements.
- `stitch_tiles()`'s pyramid-level-selection logic (which level a `target_size` request sources from) is factored out into a new pure helper, `_select_pyramid_level()`, so `estimate_image_memory()` can predict the same canvas size `stitch_tiles()` would actually allocate, without the two implementations silently drifting apart. No behavior change to `stitch_tiles()` itself.
- `extract_cloupe()`'s inline `spot_diam` derivation (bin_size_px, else 10um-equivalent from microns_per_pixel, else 1.0) is similarly factored into `_spot_diam_from_spatial()`, reused by `estimate_image_memory()` for the same reason.

# cloupe_extract 0.3.0

## Breaking changes

- **Tissue image reconstruction no longer defaults to native resolution.** `extract_cloupe()` gained `px_per_bin` (default `4.0`): the target tissue-image resolution, expressed as output pixels per finest-grid bin (or per nominal 10um cell for cell-segmentation-mode files), rather than a fixed fraction of native resolution or a hardcoded pixel count -- this keeps output size bounded by the sample's physical bin size, not by how large its capture area happens to be. For a large real Visium HD sample tested this session, unconditional native-resolution reconstruction was ~3.7 billion pixels: a confirmed crash risk both here (Pillow's decompression-bomb guard tripping on reload) and downstream in `Loupe2R` (R's `png::readPNG()` hitting its 30 GB double-precision vector memory limit). Pass `px_per_bin=None` to opt back into the old, only-ever behavior (full native resolution, no resize) -- the same code path as before, just no longer the default.
- **`scalefactors_json.json`'s `tissue_hires_scalef`/`tissue_lowres_scalef` are no longer hardcoded to `1.0`.** They now reflect the real resize ratio whenever `px_per_bin` downsamples the image (still registered under both keys -- there remains only one stored raster, no real two-tier hires/lowres system). Both `Loupe2R::cloupe_to_seurat()` and `loupe2py`'s `cloupe_to_anndata()` already stored raw, unscaled fullres coordinates and passed the scale factor through generically, so this requires no logic changes in either downstream consumer.

## Bug fixes

- **Fixed `stitch_tiles(target_level=...)`: previously always allocated its canvas at the tile pyramid's native `Dims` regardless of which level was requested**, so any non-default `target_level` produced a mostly-blank, wrongly-placed image (documented as a known issue since the last release). The canvas is now sized to the selected level's own resolution. This also underlies the `px_per_bin` fix above: `stitch_tiles()` gained a `target_size` parameter that auto-selects the coarsest tile-pyramid level that still meets the requested resolution (never upsampling source tiles), then does one final resize to the exact target -- so downsampled requests also skip decoding native-resolution tiles entirely, not just the final image size.

# cloupe_extract 0.2.0

## Breaking changes

- **An unrecognized `.cloupe` format version now aborts `extract_cloupe()` by default, instead of just warning.** Previously, a file reporting a format version outside `_TESTED_VERSIONS` printed a warning and extraction proceeded anyway — silently guessing on an undocumented, reverse-engineered format is the wrong default for a data-recovery tool. `extract_cloupe()` now raises `UnvalidatedFormatVersionError` before extracting anything, unless called with the new `version_check=False`, which restores the previous warn-and-proceed behavior and puts the responsibility for verifying the result on the caller. `check_format_version()` itself is unchanged — it only ever inspects and returns; `extract_cloupe()` is what acts on the result.
- `format_info.json` (detected versions + warnings) is still written even when `version_check=True` raises, so the specific detected versions remain on record — though note it won't survive past the exception if you're using the default auto-cleaned temp directory (pass `outdir=`/`keep_files=True` in `loupe2py`/`Loupe2R`, or your own `outdir` here, if you want it to persist).
- The CLI (`python -m cloupe_extract.extract`) gained a `--no-version-check` flag, the equivalent of `version_check=False`.
- New: `UnvalidatedFormatVersionError`, exported from `cloupe_extract` (`from cloupe_extract import UnvalidatedFormatVersionError`) and re-exported from `loupe2py` for convenience.

# cloupe_extract 0.1.0

Initial release: split out of `loupe2py` into its own independently pip-installable package, so `Loupe2R` (the Seurat sibling package) could depend on something more aptly named than a package literally called `loupe2py`. No behavior change from `loupe2py` 0.2.2 — same code, moved. See `loupe2py`'s and `Loupe2R`'s own `NEWS.md` for the split itself.
