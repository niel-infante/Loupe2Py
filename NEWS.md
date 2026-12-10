# loupe2py (development version)

Work for the JBT manuscript revision; see `improvements/paper-revision-roadmap.md`. The release number is decided at release time.

## Image resolution in microns per pixel (breaking; 2026-12-10)

- **`cloupe_to_anndata()`'s `px_per_bin` is replaced by `um_per_px` (default 2.0)**: the embedded image is 2 µm per pixel for every layout. Unchanged for Visium HD bins; finer for cell segmentation (2.5 → 2.0 µm/px) and for 55 µm spots (~16 → 2.0 µm/px, previously coarser than Space Ranger's own hires image). See `cloupe_extract`'s NEWS. `cloupe_to_spatialdata()` is unaffected: it keeps the native image as a lazy pyramid.

## Standard Visium (55 µm spots) supported (2026-12-03)

- **Visium v1 and CytAssist 6.5 mm and 11 mm 55 µm files now import by default, exactly**, grid indices included, from per-slide-type grid tables in `cloupe_extract` (see its NEWS). On the four public samples, `cloupe_to_anndata()` is identical to squidpy's `read.visium()` reading Space Ranger's output: positions, grid, spot diameter, and the hexagonal neighbour graph `sq.gr.spatial_neighbors(coord_type="grid", n_neighs=6)` builds from them. New opt-in test: `LOUPE2PY_SPOTS_TEST_DIR`.
- `cloupe_to_spatialdata()` represents 55 µm spots as circles of the spot diameter (shapes `<lib>_spots`, table `spots`). Centres and radius are identical to `spatialdata_io.visium()`'s.

## Validation on public data (roadmap Phase 5)

- **The integration tests use public data and check equality, not correlation.** The private sample's fixture is replaced by `tests/fixtures/crc_008um_expected.json` and `kidney_cell_expected.json`. Their values come from Space Ranger's own output for the public 10x Visium HD CRC and Kidney samples (`tests/fixtures/make_fixtures.py`). The tests now require exact agreement with Space Ranger:
  - **CRC (`LOUPE2PY_TEST_DIR`):** the count matrix entry by entry, pixel positions, grid indices, all 10 clusterings, and the UMAP with its missing set.
  - **Kidney (new `LOUPE2PY_CELLSEG_TEST_DIR`):** the counts, cell centroids, and every polygon vertex.
- **Loupe Browser annotations checked against Loupe Browser's own export** (paper Table 1b). The public Mouse Ovary cell-segmentation file was annotated in Loupe Browser 9.1.0 with labels chosen to break CSV round-trips and type inference: a comma, quotes, back quotes, leading and trailing spaces, `NA`, `TRUE`, a track named `"`, Unicode, two renamed clusters, and a group made from a filter. All 7 of Loupe Browser's CSV exports match `cloupe_to_anndata()` for every cell, including which cells are unlabelled. Renamed clusters are Loupe Browser's separate track `<clustering> (Override)`, imported as is. New opt-in test: `LOUPE2PY_ANNOTATED_TEST_DIR`. Loupe Browser also saves filters, gene lists and image settings into the file; these are not imported.
- **New `paper/` reproduction package:** one script per table and figure, plus `00_download.sh` and `datasets.tsv` (URLs and SHA-256 of every public file) and `run_all.sh`.
- `adata.uns["bin_size_um"]` is now exactly 8.0 for 8 µm bins (was 7.999999999999999); downsampled tissue images are no longer stretched by part of a pyramid pixel. See `cloupe_extract`'s NEWS.

## Large files (roadmap Phase 4 stress test)

- **Reviewer 1's 11 mm Visium HD file reads with bounded memory.** It took 46 min (estimate: under 3 min) because `cloupe_extract`'s count-matrix read peaked at ~3× the matrix's own size and the laptop swapped. The matrix is now streamed straight into its final form, and cell outlines are parsed without a Python object per vertex; see `cloupe_extract`'s NEWS. `cloupe_to_anndata()` now imports it in 1.5 min with a 13.8 GB peak memory footprint (estimate: ~17 GB).
- **QC totals no longer copy the matrix.** `total_counts` came from `X.sum(axis=1)`, which makes scipy upcast all int32 counts to an int64 copy first: a transient 6 GB on the 11 mm file. They are now summed one block of rows at a time, with identical values and dtype (int64).
- **The up-front estimate now includes memory**, counting `cloupe_to_anndata()`'s own `layers['counts']` copy, and warns when it exceeds 75% of RAM.
- No more spurious "Variable names are not unique" warning: duplicate gene names are made unique (same result as `var_names_make_unique()`) before the AnnData object is built.

## Fixes and checks from testing more data types (roadmap Phase 4)

- **Fluorescence images:** multichannel IF files were cut to their first channel, and 16-bit channels clipped. Both are fixed in `cloupe_extract`; see its NEWS.
  - `cloupe_to_anndata()` stores the colour composite Space Ranger's own hires image shows (r ≥ 0.998 on a 16-bit HD sample), with the channel names and colours in `uns['spatial'][lib]['metadata']['image_channels']`.
  - `cloupe_to_spatialdata()` gives a **multichannel image, one channel per stain at the file's own bit depth** (raw uint16 for 16-bit IF), rather than RGB.
- **Feature types:** `var['feature_types']` now comes from the file, e.g. "Antibody Capture", instead of always "Gene Expression". A third kind of synthetic total row (`normalized_sum_*`) is no longer kept as fake features.
- **New `layout_check` argument** (default `True`) on `cloupe_to_anndata()` and `cloupe_to_spatialdata()`. It refuses spaceranger-aggr (multi-library) files and standard 55 µm Visium files, which are not handled correctly yet (`cloupe_extract.UnsupportedLayoutError`); `False` overrides. Space Ranger 3.1.2 and Visium HD 3′ files are validated exact.

## New: `cloupe_to_spatialdata()`

- **A SpatialData object that keeps the file's geometry** (JBT reviewer 2, comment 7). For cell-segmentation files it holds the exact cell polygons; for binned files, exact bin outlines. It also holds the full-resolution tissue image as a lazily read multiscale pyramid built from the `.cloupe`'s own tiles, plus the `AnnData` table annotating the shapes. Element names follow `spatialdata_io.visium_hd()`. On the public Kidney sample its polygons and counts are identical to that reader's output from Space Ranger's `outs/`: all 148,056 polygons exactly equal, 0 differing count entries. Kidney builds in ~6 s and CRC (516,880 bins) in ~13 s / 4.6 GB, since the image is not read until used. Optional dependencies: `pip install "loupe2py[spatialdata]"`.
- **Space Ranger maps the Visium HD bin grid to the image with a homography, not an affine transform.** On CRC an affine fit leaves 1.1 px of residual, while a homography fits all 516,880 bin centres to 5e-10 px. Bin outlines are the grid corners mapped through that fitted homography.

## Major change: no more intermediate files

- **`cloupe_to_anndata()` builds the object in memory from `cloupe_extract.read_cloupe()`.** It no longer writes and re-reads MTX/CSV text. On the public CRC sample (217 M nonzero counts) on an M1 Pro it takes 11 s / 5.2 GB max RSS without the image and 18 s / 5.5 GB with it, where the text round trip took ~11 min and ~10 GB. The Kidney sample takes 7 s. The RSS includes `layers["counts"]`, a deliberate second copy of the counts. Checked against the official `filtered_feature_bc_matrix`: 0 of 9.37 billion CRC matrix entries differ (0 of 2.68 billion for Kidney).
- **Labels arrive exactly as stored.** Cell tracks (Loupe Browser annotations) and Space Ranger clusterings are categoricals with the file's own category order (`Cluster 1, Cluster 2, ..., Cluster 10`, not a text sort). Labels with commas no longer split columns, and `"01"` no longer becomes `1`. Both had happened through the unquoted CSV and pandas type inference; reported by a JBT reviewer.
- **Positions are full float64 precision**, identical to Space Ranger's `tissue_positions.parquet`; they were previously rounded to 4 decimals.
- `outdir` / `keep_files` now only mean "also write the extracted files" (`cloupe_extract.write_cloupe_data()`); they're not needed to build the object.
- `read_cloupe` is re-exported from `loupe2py`. New `anndata_from_cloupe_data()` builds the object from a `CloupeData`.

## Bug fixes

- **The tissue image was misplaced relative to the spots by up to ~4 bins** (cloupe_extract's tile-stitching fix; see its `NEWS.md`). `adata.obsm['spatial']` was always correct; the image in `adata.uns['spatial']` was not. Re-extract any object made with an earlier version if you overlay spots on the image.
- **Barcodes excluded from Space Ranger's secondary analysis no longer sit at UMAP (0, 0) in an "Unassigned" cluster.** Their `obsm['X_umap']` rows are NaN and their `obs['sr_*']` cluster labels are missing (NaN), matching Space Ranger's own `analysis/` outputs, which omit them. New boolean `obs['sr_in_secondary_analysis']` marks them; their counts and positions are kept.

## New features

- `adata.uns['cloupe_provenance']`: sample name, description, pipeline name, library types and source image file, as recorded in the `.cloupe` file. The Space Ranger version is not recorded in `.cloupe` files.

# loupe2py 0.5.0

## Breaking changes

- **Tissue image reconstruction no longer defaults to native resolution.** `cloupe_to_anndata()` gained `px_per_bin` (default `4.0`, passed straight through to `cloupe_extract.extract_cloupe()`): the target tissue-image resolution, expressed as output pixels per finest-grid bin, rather than always reconstructing at full native resolution. For a large real Visium HD sample, native-resolution reconstruction was a confirmed crash risk -- `Image.open()` re-loading the saved PNG (this package's own `anndata_io.py`) tripped Pillow's decompression-bomb guard. Pass `px_per_bin=None` to opt back into the old, only-ever behavior. `adata.uns['spatial'][lib]['scalefactors']['tissue_hires_scalef']`/`['tissue_lowres_scalef']` are no longer hardcoded to `1.0` -- they now reflect the real resize ratio; this package's own coordinate handling already passed the scale factor through generically, so no other logic changed. See `cloupe_extract`'s own `NEWS.md` for the underlying fix.

# loupe2py 0.4.0

## Breaking changes

- **An unrecognized `.cloupe` format version now aborts extraction by default, instead of just warning.** Previously, `cloupe_to_anndata()`/`extract_cloupe()` printed a warning and extracted anyway when a file's internal format version fell outside the validated set — silently guessing on an undocumented, reverse-engineered format is the wrong default for a data-recovery tool. Both functions now raise `cloupe_extract.UnvalidatedFormatVersionError` (re-exported as `loupe2py.UnvalidatedFormatVersionError`) before extracting anything, unless called with the new `version_check=False`, which restores the previous warn-and-proceed behavior and puts the responsibility for verifying the result on the caller.
- If you extract files whose format versions aren't yet in `cloupe_extract`'s validated set, either get that version added (open an issue with a paired SpaceRanger sample) or pass `version_check=False` explicitly.

# loupe2py 0.3.0

## Breaking changes

- **The `.cloupe` extraction core is now a separate package, `cloupe_extract`.** It previously lived inside `loupe2py` itself (`src/loupe2py/extract.py`, `src/loupe2py/_vendor/`), which was confusing for `Loupe2R` (the Seurat sibling package): installing a Python package literally named `loupe2py` to get Seurat support read as a naming mismatch. `cloupe_extract` now lives at `cloupe_extract/` in this same repo, is independently pip-installable, and `loupe2py` depends on it (declared in `pyproject.toml`, installed automatically). `Loupe2R` now depends on `cloupe_extract` directly instead of `loupe2py`.
- `from loupe2py import cloupe_to_anndata, extract_cloupe` still works exactly as before — `extract_cloupe` is re-exported from `cloupe_extract` for convenience. Only direct imports of `loupe2py.extract` or `loupe2py._vendor` break; use `cloupe_extract.extract` instead (`pip install` already pulls `cloupe_extract` in as a dependency, no separate install step needed).
- `loupe2py` remains **AGPL-3.0-or-later** — `cloupe_extract` is the package that actually vendors the AGPL-3.0-licensed `cellgeni/cloupe` parser now, and `loupe2py` inherits the same license as a practical matter, since it's not usable without `cloupe_extract`.

# loupe2py 0.2.2

## Bug fix

- **Fixed imprecise cell-segmentation positions by reading the exact boundary data the file already contained.** `get_cellseg_projection()` computed each cell's position by averaging the centers of `CellSegs`' `Centers`/`Sizes` rects — a coarse rectangular decomposition of the cell mask. On a real paired sample (Visium HD Human Kidney, SpaceRanger 4.0.1), that rect decomposition covered only ~69% of the 2 µm bins SpaceRanger itself assigns to each cell, biasing the averaged position by a small but real amount (mean ~7 px / ~2 µm off official ground truth).
- `CellSegs` also carries a `GeoJSON` field — the exact polygon boundary for every cell, confirmed coordinate-for-coordinate identical to SpaceRanger's own `segmented_outputs/cell_segmentations.geojson` — that was never read. `get_cellseg_projection()` now computes each cell's true area centroid from this polygon data via the shoelace formula, and falls back to the rect-average only for the rare barcode (or whole file) without `GeoJSON`. Re-validated against the same real kidney sample: position now matches official ground truth **exactly** (0.0 px mean/median/max distance across all 148,056 cells), not just closely.
- Confirmed all 6 real cell-segmented `.cloupe` files checked across this project (5 private, 1 public) have `GeoJSON` present, so this is expected to be the common path, not an edge case.
- If you've used `cloupe_to_seurat()`/`cloupe_to_anndata()` on cell-segmentation-mode `.cloupe` files, re-extract for exact positions; the previous result was close (small px-scale bias) but not exact.

# loupe2py 0.2.1

## Bug fix

- **Fixed inflated count totals from synthetic per-file rows leaking into the count matrix.** Every `.cloupe` file's `Matrices` section appends built-in aggregate rows after the real genes — one `type_sum_<FeatureType>` row per feature type and one `genome_sum_<Reference>` row per reference genome — each holding that barcode's *entire* total for the category, not a real gene's count. `extract_cloupe()` previously wrote these out as if they were ordinary genes, in `features.tsv.gz`/`matrix.mtx.gz` and therefore in every `AnnData`/`Seurat` object built from them. For a typical single-feature-type, single-genome sample (the common case), this meant every cell's real gene sum, a `type_sum` row equal to that same sum, and a `genome_sum` row equal to it again — totaling exactly **3x** the correct value for standard per-cell metrics (`nCount_Spatial`/`total_counts`), and silently deflating `percent.mt` by the same factor.
- New `exclude_synthetic_totals()` drops these rows (matched by ID prefix, not position, so it generalizes to files with multiple feature types or reference genomes) before the count matrix, feature list, or any downstream metric is built.
- **If you've run `cloupe_to_seurat()` or `cloupe_to_anndata()` on any `.cloupe` file with a `loupe2py` version before this one, re-extract** — per-cell total counts and `percent.mt` were wrong, and two bogus "genes" (`type_sum_...`, `genome_sum_...`) were present in the feature list. Confirmed via paired official SpaceRanger output on two independent real Visium HD samples: after this fix, every real (gene, barcode) count matches exactly (not just correlates) — this was purely an extra-rows issue, not corruption of the real per-gene values themselves.
- This affects any `.cloupe` file, not just probe-based/FFPE chemistry specifically — it's a property of the `.cloupe` format's own `Matrices` section, not something specific to the samples it was first found on.
- Also extends `_TESTED_VERSIONS` to cover container format `8.0.0` and matrix format `6.2.0`, validated on the same sample that surfaced this bug.

# loupe2py 0.2.0

## License change

- `loupe2py` is now formally licensed **AGPL-3.0-or-later**, resolving the "not yet finalized" note that had been carried since initial development. This package vendors AGPL-3.0-licensed code from [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe) directly into its own source (`src/loupe2py/_vendor/cloupe.py`), which makes the combined work AGPL-3.0 under that license's terms. See the README's [License](https://github.com/niel-infante/Loupe2Py#license) section.

# loupe2py 0.1.1

## Bug fix

- **Fixed spatial coordinate corruption for cell-segmentation `.cloupe` files.** `get_cellseg_projection()` read the `CellSegs` `Centers` array as interleaved `(x, y)` pairs; it's actually stored as struct-of-arrays (all x values, then all y values). This silently scrambled pixel coordinates for 30-40% of cells in every real cell-segmented `.cloupe` file checked, producing a visible diagonal artifact (`pxl_row_in_fullres ≈ pxl_col_in_fullres`) in spatial plots. Also removed a second, previously-unreported bug in the same function: `Centers` values are already in full-resolution image pixel coordinates and were being incorrectly divided by `MicronsPerPixel` on top, mis-scaling every cell-segmented sample (not just the diagonal-affected fraction).
- If you've run `cloupe_to_seurat()` (via Loupe2R) or `cloupe_to_anndata()` on any `_cell.cloupe` file with a `loupe2py` version before this one, re-extract — the spatial coordinates were wrong.
- This does not affect Visium HD (binned) `.cloupe` files, which use a different code path.
- Clarified (no behavior change): `array_row`/`array_col` are unconditionally `(0, 0)` for cell-segmentation data, since there's no fixed grid for cell segments to round to — not an approximation, just not a meaningful value for this data type. Real pixel coordinates (what drives plot placement) are unaffected.

# loupe2py 0.1.0

Initial release: `cloupe_to_anndata()`.
