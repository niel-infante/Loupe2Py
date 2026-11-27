# cloupe_extract (development version)

Work for the JBT manuscript revision; see `../improvements/paper-revision-roadmap.md`. The release number is decided at release time.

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
