# Loupe2R / Loupe2Py — JBT Paper Revision Roadmap

> Governing document for the JBT manuscript revision. Unlike the other files in this
> directory, which are design sketches for possible future work, this one tracks committed
> work. It covers both repos (`Loupe2Py`, including `cloupe_extract`, and `Loupe2R`), since
> the shared core lives here. Each phase heading carries its status; update it as work lands.
> Approved 2026-11-27.

| Phase | Status |
|---|---|
| 0 — Logging | **DONE** 2026-11-27 |
| 1 — Core correctness fixes | **DONE** 2026-11-27 (results below; both front ends checked end to end on Kidney) |
| 2 — Remove text intermediates | **DONE** 2026-11-27 (results below; 664 s → 33 s in R, 0 differing matrix entries) |
| 3 — Segmentation geometry | **DONE** 2026-11-27 (results below; polygons identical to official, matches spatialdata-io exactly) |
| 4 — Data-type coverage | **Code DONE** 2026-11-30 (support matrix measured; 11 mm stress test fixed: needless count-matrix copies removed). 55 µm Visium **supported** 2026-12-03 (v1, CytAssist 6.5 mm and 11 mm slides: every standard Visium slide type; exact incl. grid, validated on held-out samples). Open decision: Xenium/LoupeR test file |
| 5 — Reproduction package and validation numbers | **DONE** 2026-12-03 (user annotations added as Table 1b). `paper/run_all.sh` regenerates everything from a verified download; reader-facing checks in `papers/Loupe2R/supplement/` |
| 6 — Release | Not started |
| 7 — Manuscript and response letter | Not started |

## Context

JBT returned **Revise and resubmit** on 2026-11-20; resubmission is due **2027-01-04** (~5 weeks).
Reviewer 1 had two minor points: does it work on Xenium, and the misleading "may take several
minutes" message. Reviewer 2 asked for a major revision: eight shortcomings, Table/Figure
requests, a missing benchmark table, and three "worth considering" items. Reviewer 2 also
reproduced our counts, positions, clusterings and UMAP on independent data, so the core claim
holds. Most of their points are correct, and several are confirmed directly in the code.

**What inspecting the code and data confirmed (2026-11-27):**

- **Tile stitching bug (R2 #5) — real, and worse than they estimated on CRC.** The tile set uses
  the Deep Zoom layout: `TileSize=512` and `TileOverlap=1`. Tile 0_0 is 513 px, interior tiles
  are 514 px, and column 0 of tile c+1 is identical to column 512 of tile c (mean abs diff 0.0).
  `stitch_tiles()` (`extract.py:287-314`) places tiles every `TileSize − overlap` = 511 px
  instead of every 512 px. Inside the CRC capture area that shifts the image
  **79–127 px (22–35 µm, 2.7–4.3 bins) horizontally and 0–44 px vertically** relative to the
  bins, and leaves the last ~145 columns blank. Our Figure 1 caption and the Results claim that
  the 0.79 correlation is "compression, not registration error" are therefore wrong and must be
  retracted.
- **Run time and memory (R1, R2 #1, "remove intermediates").** Our own benchmark measured
  664 s, 10.4 GB RSS and 24 GB peak for `cloupe_to_seurat()`, against 34 s for
  `Load10X_Spatial()`. The causes: the vendored parser decodes 217 M nonzero counts with
  `struct.unpack` into Python tuples (`_vendor/cloupe.py:197-220`, several GB of Python
  objects), and the counts then make a gzip text MTX round trip.
- **CSV fragility (R2 #4) — real.** The writers are unquoted (`extract.py:1026-1040`), and the
  readers use type inference (`anndata_io.py:244-258`, `cloupe_to_seurat.R:262-280`).
  Positions are also rounded to 4 decimals (`extract.py:945`), which is the "small epsilon"
  Reviewer 2 saw.
- **UMAP (0,0) (R2 #8) — real.** 517 of 516,880 CRC barcodes are exactly (0,0). The projection's
  `Index` sub-block is a compression chunk index, not a validity mask. Cell-seg positions also
  fall back to (0,0) (`extract.py:621`).
- **Stale fixture (R2 #3) — real.** `tests/fixtures/cloupe_008um_expected.json` comes from the
  private Samuelson mouse sample. Its `n_features=19072` most likely still includes the two
  synthetic total rows, so it predates the 0.2.1 fix.
- **Unused provenance.** `Runs[0].Metadata` (`LoupeMetadata` / `RawPipelineMetadata`) holds the
  pipeline information, and the tile set's `Name` field holds the source image file
  (`Visium_HD_Human_Colon_Cancer_image.btf`).

## Reviewer comment → phase

| Comment | Phase |
|---|---|
| R1: Xenium? | 4, 7 |
| R1: "several minutes" estimate | 2 |
| R2 #1: motivation; baseline vs standard readers | 5 (Table 2), 7 (reframe) |
| R2 #2: full-matrix equality | 5 |
| R2 #3: fixture; one script per table/figure; release | 5, 6 |
| R2 #4: CSV quoting / type inference | 2 |
| R2 #5: tile stitching | 1 |
| R2 #6: v1/CytAssist 55 µm, HD 3′, IF, aggr | 4 |
| R2 #7: segmentation geometry / SpatialData | 3 |
| R2 #8: excluded barcodes at UMAP (0,0) | 1 |
| Table 1, Figure 1, Figure 2, missing benchmark table | 5 |
| Worth considering: SpatialData, no text intermediates, cite LoupeR/loupepy | 3, 2, 7 |

## Decisions

| ID | Decision | Status |
|---|---|---|
| D1 | Geometry scope | **Resolved:** implement both: `cloupe_to_spatialdata()` (Python) and Seurat FOV/Segmentation (R) |
| D2 | Data-type scope | **Resolved:** test everything; publish a support matrix; refuse unsupported layouts explicitly; narrow the title to Visium HD unless 55 µm passes full validation. **Update 2026-12-03:** 55 µm v1 and CytAssist 6.5 mm and 11 mm files now pass full validation (Table S1), so the title need not narrow; the user decides the wording at Phase 7 |
| D3 | Where the reproduction scripts live | Default: `Loupe2Py/paper/`, so they are versioned with the tagged core |
| D4 | Release channel | Default: GitHub tags, releases and Zenodo DOIs. PyPI is optional; decide at Phase 6 because it is outward-facing |

---

## Phase 0 — Logging (S, first)

Copy the BaitBench `improvements/` pattern into `Loupe2Py/improvements/`:
- `INDEX.md`: one line per entry, with a link, a hook and a bold status.
- `paper-revision-roadmap.md`: this plan, used as the governing document (context, comment map,
  decisions table, phases with status, dependency graph, verification).
- `standard-visium-55um.md`: status "future work, attempt only if Phase 4 is done by ~Dec 13".
  Requirements: recover array_row/col by fitting the hex spot lattice to pixel coordinates
  (v1 barcodes don't encode the grid), validated against official `tissue_positions.csv`;
  spot diameter 55 µm/mpp; fiducials; differences between v1 and CytAssist images.
- `aggr-support.md`: multiple libraries and images in one file.
- `upstream-cellgeni-frombuffer.md`: offer the parser speed-up upstream.
- Move the existing R integer-image-array note from `Loupe2R/CLAUDE.md` into an entry.
- Point the "Future work" sections in all three `CLAUDE.md` files at `improvements/`.

## Phase 1 — Core correctness fixes (`cloupe_extract`; blocks the figures)

1. **Stitching** (`extract.py` `stitch_tiles()`): for col>0 / row>0, crop the leading
   `TileOverlap` px and paste at `(col·TileSize, row·TileSize)`, at every pyramid level. Add a
   `region=` (ROI) argument that decodes only the tiles it intersects; Figures 1 and 2 need
   this, since they currently build the 3.7 Gpx native image just to crop it. Rewrite the fake
   in `cloupe_extract/tests/test_extract_helpers.py` (≈L443-475) to emit Deep Zoom tiles, and
   add a test that a synthetic gradient cut into tiles and stitched back is pixel-exact.
2. **Excluded barcodes**: set non-spatial projection rows that are exactly all-zero to NaN, and
   add an obs/meta.data flag `sr_in_secondary_analysis`. Use NaN instead of (0,0) for cell-seg
   barcodes with no position. Record what label clusterings give those barcodes.
3. **Provenance**: parse `Runs[0].Metadata` into `format_info["pipeline"]` (Space Ranger
   version, sample ID) and the image source name. Surface them in `uns` and `Misc()`.

**Phase 1 results (2026-11-27):**
- **Stitching fixed** (`_tile_layout()`, `stitch_tiles(region=...)`). On CRC, against the official
  hires image, measured by phase correlation on a 3×3 grid (`paper/registration_check.py`):

  | | Pearson r | Max offset |
  |---|---|---|
  | Old (0.4.0) | **0.7952** | 115.7 px (31.7 µm) |
  | Fixed | **0.9983** | 0.7 px (0.2 µm) |

  The manuscript's r = 0.79 came entirely from this bug. Deep Zoom round-trip and region unit
  tests fail on the old code and pass on the fix.
- **Excluded barcodes**: the 517 all-zero UMAP rows on CRC are *exactly* the barcodes absent from
  the official UMAP and graph-based clustering, and all 10 clusterings mark them unassigned
  (key −1). The rest of the UMAP matches the official values to 1.8e-15. Embeddings are now NaN,
  clusters NA, and both front ends carry `sr_in_secondary_analysis`. Official cluster labels are
  integers (`6`) while the `.cloupe` has `"Cluster 6"`; Table 1 must compare them with that
  mapping.
- **Cell-seg (0,0)**: now NaN. This also fixed the rect fallback copying 0.0 for barcodes that
  had no rects either; a new unit test caught it.
- **Provenance — plan changed.** The `.cloupe` does **not** record the Space Ranger version.
  `PipelineVersion` is empty in CRC, Kidney (4.0.1) and PL4 (4.1.0). What *is* recorded: sample
  name (`Visium_HD_Human_Colon_Cancer`), description, pipeline name (`SPATIAL_RNA_COUNTER_PD`),
  library types, and the source image (`Visium_HD_Human_Colon_Cancer_image.btf`). These are
  exposed as `format_info["provenance"]`, `uns['cloupe_provenance']` and
  `Misc(srt, "cloupe_provenance")`. **Table 1's Space Ranger versions must come from the official
  outputs** (`metrics_summary.csv` / web summary / dataset page), not from the `.cloupe`.

## Phase 2 — Remove text intermediates (R2 #4, R1 timing, "worth considering")

1. **Vendored parser** (`_vendor/cloupe.py`): replace `struct.unpack` with `np.frombuffer` for
   the CSR values/pointers/indices, projections and UMICounts. Downcast to int32 after checking
   the values are integral. Mark it as a local divergence with a header comment, as the
   vendoring rule in `cloupe_extract/CLAUDE.md` requires.
2. **New in-memory API** `read_cloupe(...) -> CloupeData` (dataclass) in `extract.py`:
   - CSC counts (features×barcodes, int32), barcodes, features DataFrame
   - positions at full float64 precision, scalefactors, uint8 image
   - projections dict, plus clusterings and cell tracks as string → categorical with order kept
     (today the categories sort as text, "Cluster 1, Cluster 10, Cluster 11, …"; use the
     `groups` order from the clustering metadata)
   - optional cell boundaries, format_info, run metadata

   Reuse the existing helpers unchanged: `get_spatial_projection`, `parse_array_position`,
   `read_clusterings`, `exclude_synthetic_totals`, `target_image_size`, `_spot_diam_from_spatial`.
   `extract_cloupe()` becomes a thin file writer on top of it (csv module, `QUOTE_MINIMAL`
   everywhere), kept for the CLI and debugging.
3. **`loupe2py`** (`src/loupe2py/anndata_io.py`): build directly from `CloupeData`. No temp dir
   unless `outdir` or `keep_files` is set.
4. **`Loupe2R`** (`R/cloupe_to_seurat.R` L103-281): call `cloupe_extract$read_cloupe()` through
   reticulate. scipy CSC becomes a `dgCMatrix` and pandas Categorical becomes a factor, so
   strings are preserved. Drop `ReadMtx` and `read.csv`. Keep the current column-name
   sanitising, but record the original track names in `Misc()`.
5. **Progress and time estimate**: get nnz from the index block (cheap) and print a calibrated
   estimate, then per-stage elapsed times. This replaces the "(may take several minutes)"
   strings in `anndata_io.py:122` and `cloupe_to_seurat.R:103`.
6. **Tests**: round-trip labels in both front ends: `01`, `Tumor, invasive`, embedded quotes and
   newlines, unicode, `NA`, `TRUE`, empty. Measure CRC run time and peak memory before and
   after, and report the numbers whatever they turn out to be.

**Phase 2 results (2026-11-27):**
- **Where the time went.** Profiling showed decompression and parsing take seconds. The 11 minutes
  were the text round trip: ~3 GB of MTX written and gzipped at level 9 on one thread, then
  re-parsed, with R's `ReadMtx` especially slow. Memory went to `struct.unpack` tuples (6.7 GB for
  one 217M-element array).
- **Speed and memory.** M1 Pro, CRC (217 M nnz, 516,880 bins), measured in isolation:

  | | Before | After, no image | After, with image |
  |---|---|---|---|
  | `cloupe_to_seurat()` | 664 s / 10.4 GB max RSS (24.3 GB footprint), no image | **33 s / 7.2 GB** (10.7 GB footprint) | 45 s / 7.5 GB |
  | `cloupe_to_anndata()` | ~11 min | **11 s / 5.2 GB** | 18 s / 5.5 GB |

  Kidney (44 M nnz): Python 7–8 s / 2.6 GB; R 16–18 s / 3.2–3.8 GB. The time estimate fell
  within its stated 0.5–2× range on both files. **Not yet compared against the standard readers
  (Table 2)**: the old benchmark had `Load10X_Spatial()` at 34 s on CRC, so the R path is now
  about level with it, and Python is faster.
- **Full-matrix equality, through the new path**, against the official `filtered_feature_bc_matrix`:
  CRC 0 of 9.37 billion entries differ, Kidney 0 of 2.68 billion; nnz identical. Total UMI is
  identical when summed in integer or double. scanpy's float32 `.X` sums to 270,335,200 vs the
  true 270,335,193, a float32 precision artefact, so **sum in int64 for Table 1**. CRC positions
  match `tissue_positions.parquet` exactly (max |Δ| = 0; the previous 5e-5 was our 4-decimal CSV).
- **A detour worth remembering.** A hand-rolled zlib loop for the preallocated decompression
  passed its unit tests but hung on the real file. Real `.cloupe` array blocks are thousands of
  concatenated gzip members, and copying the remaining input at each boundary was quadratic.
  Fixed by `GzipFile.readinto()` into the preallocated buffer, with a 5,000-member regression
  test. Unit tests built on fakes didn't represent the real member layout; time real files.
- **reticulate's scipy→`dgCMatrix` conversion rejects int32 data**, so Loupe2R builds the
  `dgCMatrix` from the three arrays itself, freeing each Python copy as it goes.

## Phase 3 — Segmentation geometry (D1)

1. `cloupe_extract`: add an `include_boundaries` option that returns the `CellSegs.GeoJSON` rings
   already parsed in `_cellseg_positions_from_geojson()`, as ragged vertex arrays.
2. `loupe2py`: new `src/loupe2py/spatialdata_io.py`, exposed as `cloupe_to_spatialdata()` behind
   an optional `loupe2py[spatialdata]` extra:
   - table: the AnnData from `cloupe_to_anndata()`
   - shapes: cell polygons (`ShapesModel`), or bin squares/circles in binned mode
   - image: a multiscale `Image2DModel` built from the tile-pyramid levels

   Compare against `spatialdata_io.visium_hd()` on the same sample.
3. `Loupe2R`: for cell-seg files, attach `CreateCentroids` + `CreateSegmentation` → `CreateFOV`
   alongside VisiumV2, following the design already scoped in `Loupe2R/CLAUDE.md`. Check that
   real polygons render, not just that the object builds.
4. Validation row for Table 1: Kidney polygon vertices identical to the official
   `cell_segmentations.geojson`.

**Phase 3 results (2026-11-27):**
- **Polygons are exact.** The embedded GeoJSON holds 148,061 single-ring Polygons (5 belong to cells
  Space Ranger filtered out). All 148,056 matched polygons are **vertex-for-vertex identical** to the
  official `cell_segmentations.geojson`. Our centroids match shapely/GEOS centroids of the official
  polygons to **3.3e-11 px**, after shifting each ring to its first vertex; unshifted, the shoelace
  sum lost 1.6e-8 px to cancellation.
- **`cloupe_to_spatialdata()`** (Kidney 6 s; CRC 13 s / 4.6 GB) **matches `spatialdata_io.visium_hd()`
  on the official outputs exactly**: 148,056/148,056 polygons `equals_exact`, 0 differing count
  entries. Element names follow spatialdata-io. Two differences on our side:
  - the image is a *lazy full-resolution* multiscale pyramid built from the `.cloupe` tiles,
    whereas spatialdata-io gives only the 6,000 px hires image unless the 4 GB microscope image is
    downloaded;
  - the coordinate system is "global".

  A crop written to zarr and read back is pixel-identical to `stitch_tiles(region)`. Deep Zoom
  levels are rounded up in size, so spatialdata's ratio-based scales are under 1 level-pixel off
  at coarse levels. Documented, not fought.
- **Paper-worthy finding: bins map to the image by a homography.** An affine grid→pixel fit leaves
  1.14 px of residual on CRC; a homography fits all 516,880 bins to 4.7e-10 px. Bin outlines are
  mapped through it (adjacent bins share edges exactly). Kidney's `CellSegs` stores its own 3×3
  `Transform` with perspective terms, consistent with this.
- **Seurat: copy Seurat's own loader, don't invent.** A separate FOV built with
  `compact = FALSE` cost 26 s and 0.8 GB, and `ImageDimPlot()` showed it transposed relative to the
  image. `CreateSegmentation(<data.frame>, compact = TRUE)` is cheap but **unplottable** in both
  `SpatialDimPlot` and `ImageDimPlot` (SeuratObject 5.4.0 / Seurat 5.6.0). The final design mirrors
  `Read10X_Segmentations()`: sf polygons → compact segmentation, stored as boundary
  `"segmentations"` inside the VisiumV2 image with `coords_x_orientation = "horizontal"`, plotted by
  `SpatialDimPlot(plot_segmentations = TRUE)` in image orientation. Kidney: **28.6 s / 4.1 GB in
  total, 7 s for polygons**. A random 2,000 polygons are vertex-identical to the official file.
  `sf` stays in Suggests, as Seurat's loader also requires it.
- **New public data** (`Visium/Loupe2R_paper_validation/kidney_cellseg/downloads/`, for
  `paper/datasets.tsv`), all from `cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_Human_Kidney_FFPE/`:
  - `…_segmented_outputs.tar.gz` sha256 `2ea099dc…f145`
  - `…_spatial.tar.gz` `e1e77279…3e0f`
  - `…_feature_slice.h5` `5f22667f…df65`
  - `…_metrics_summary.csv` `cdfcd19f…a48e`

  Full hashes are in the download log. The remote `.cloupe` sizes match our local copies
  byte-for-byte. The official segmentation, analysis/ and h5 outputs are extracted under
  `kidney_cellseg/official/`.
- `spatialdata-io` 0.7.1 is installed in the `loupe2py` env (additive install only), for this
  comparison and for Table 2.

## Phase 4 — Data-type coverage (D2, R2 #6, R1 Xenium)

Public datasets, with URLs and SHA256 recorded in `paper/datasets.tsv`:
- Visium v1 (Space Ranger 1.x/2.x)
- CytAssist FFPE 55 µm (2.x/3.x)
- Visium HD 3′ (4.x)
- an IF sample, plus our in-house PL4 (4.1.0, IF) as an internal check
- an aggr cloupe: a public one, or two public CytAssist samples aggregated with spaceranger 4.1.0
  on the HPC
- Reviewer 1's 11 mm fresh-frozen HD cell-seg file, as a size stress test

For each file: record the sections present and the format versions, run with the version check
on and off, and measure concordance with the official outputs. Classify each as
**validated / works-unvalidated / refused**.

- Fix the cheap failures:
  - multi-channel or 16-bit IF tiles (`stitch_tiles` forces RGB)
  - a non-spatial file currently gets all-zero positions; it should get no `spatial` at all
- Refuse with an explicit error: aggr (multiple libraries or images), and 55 µm until its
  improvement lands.
- Add combinations to `_TESTED_VERSIONS` only once they are validated.

**Xenium:** Xenium Onboard Analysis bundles (experiment.xenium, zarr, parquet, h5; viewed in
Xenium Explorer) appear to contain no `.cloupe`. Confirm against a public bundle. The only
Xenium → `.cloupe` route is LoupeR or loupepy, which produce non-spatial files. Build one from a
public Xenium dataset (`LoadXenium` → `LoupeR`) and report what we recover.

**Output:** a support matrix in both READMEs and as Supplementary Table S1; the title becomes
"…Visium HD .cloupe Files" unless 55 µm is validated.

**Phase 4 results (2026-11-30):**

Ten public `.cloupe` files from 10x's CDN (dataset pages rate-limited automated access, so file
names were found by probing the CDN). They live under
`Visium/Loupe2R_paper_validation/phase4/<sample>/`, with official outputs in `official/` and
SHA256s in `phase4/SHA256SUMS.txt`. Tools: `paper/survey_cloupe.py` (what's inside, what the
guard says) and `paper/concordance_check.py` (full-matrix, positions, array, spot size, UMAP,
clusterings vs official; type-aware; sums in int64).

**Support matrix (draft for README + Supplementary Table S1):**

| Data | Public sample | SR | Result |
|---|---|---|---|
| HD binned 8 µm, H&E | Human Colorectal Cancer FFPE | 4.0.1 | **Validated**: everything exact |
| HD cell segmentation, H&E | Human Kidney FFPE | 4.0.1 | **Validated**: exact, incl. polygons |
| HD **3′** binned + cell seg | Mouse Ovary | 4.1.0 | **Validated**: exact, 10/10 clusterings |
| HD binned, **16-bit IF**, 3 channels | Human Breast Cancer FFPE | **3.1.2** | **Validated**: exact over 663,857 bins (0 of 12.0 billion entries differ); composite image r ≥ 0.998 per plane vs official hires |
| HD cell seg, **11 mm**, 1.3 M cells | Human Colon Cancer FF (Reviewer 1's file) | 4.1.0 | **Validated** 2026-12-19 (official segmented output downloaded: 0 of 23.6 G entries differ, 10/10 clusterings, UMAP exact; block-wise matrix comparison, 9.0 GB peak). Now Python 0.7 min / 14.4 GB; R 1.7 min / 18.9 GB with polygons; stress test below |
| HD binned, colourised IF jpg | in-house PL4 (mouse) | 4.1.0 | Validated earlier (exact) |
| Standard Visium v1 | Adult Mouse Brain | 1.1.0 | **Refused** (format version + layout); exact except array_row/col |
| Standard Visium v1 FFPE, 8-bit IF | Mouse Brain FFPE IF | 1.3.0 | **Refused**; same; IF composite r ≈ 0.98 |
| CytAssist 55 µm | Human Breast Cancer FFPE | 2.0.0 | **Refused**; same |
| CytAssist 55 µm gene + **protein**, 16-bit IF | Human Breast Cancer FFPE | 2.1.0 | **Refused**; same, incl. 35 antibody features and 20/20 clusterings |
| `spaceranger aggr` | — | — | Not applicable to HD (10x docs: aggr does not support Visium HD); multi-library files refused |
| Xenium | — | — | Xenium Onboard Analysis writes no `.cloupe` (Xenium Explorer; Loupe only via LoupeR conversion). LoupeR-made file: pending (needs you) |

**Bugs found and fixed by this survey (all would have been silent):**
- **Native IF (multi-page TIFF) images were cut to channel 1.** They are stored as one tile set
  per channel (`SpatialImages` Type "fluorescent" + `SpatialImageSettings` colour/name, joined by
  UUID). New `image_channels()` / `stitch_image()` make the colour composite Loupe shows; Space
  Ranger's hires is the same composite (8-bit: r ≈ 0.98; 16-bit: r ≥ 0.998).
- **16-bit IF tiles (`I;16`) were clipped at 255** by the RGB conversion. They are now stitched at
  full depth; the display maps each channel linearly 0 → its max, Space Ranger's rule (measured:
  255-point within ~5% of each channel's max). SpatialData keeps raw uint16 channels.
- **Feature types were hard-coded "Gene Expression".** They now come from the matrix's own
  `FeatureTypeOffsets` table (JSON labels + offsets). Its "…Sum" categories define the synthetic
  rows, which caught a **new synthetic kind, `normalized_sum_TRUE/FALSE`**, that the name-prefix
  rule missed and would have kept as two fake features.
- **Duplicate projection names** (two `antibody_capture_2-d`) collapsed into one; both are now kept.
- **55 µm files read with `version_check=False` got wrong array indices** (pixel rounding by the
  spot diameter). They are now left unset, and a new layout check refuses 55 µm and multi-library
  files by default (`UnsupportedLayoutError`; `layout_check=False` to override). This protects
  against future 55 µm files with HD-like format versions.

**Stress test: Reviewer 1's 11 mm file (773 M nonzeros, 1.3 M cells, 9.5 GB).** M1 Pro, 32 GB.

The first run failed in both front ends:
- **Python:** 46 min, against an up-front estimate of 40 s–2.6 min.
- **R:** failed after 96 min inside `CreateSeuratObject()`.

The machine was swapping. Copies of the count matrix were alive at several points, all fixed:

| Copy | Where | Fix |
|---|---|---|
| Whole-matrix read and convert: uint64 indices, float64 values, int32 copy, CSR→CSC copy (~26 bytes/nonzero, ~14 GB) | `cloupe_extract` | New `_matrix.read_counts_csc()`: two streaming passes straight into the int32 CSC result (8 bytes/nonzero). Blocks turned out to be BGZF with a member-offset index, so members decompress in parallel. CRC: 10 s, 2.8 GB process peak, arrays identical to the old path |
| `json.loads` of the cell GeoJSON (~6 KB of Python objects per cell, ~8 GB projected) | `cloupe_extract` | Regex + one `np.fromstring` over Space Ranger's regular GeoJSON, bit-identical to `json.loads` on Kidney and Ovary; `json.loads` is kept as the fallback for anything irregular |
| `X.sum(axis=1)` upcasting all int32 counts to an int64 copy (6 GB transient) | `loupe2py` | Row sums one block at a time |
| Seurat: `CreateSeuratObject()`'s `CalcN()` builds `counts > 0`, a logical copy (where the R run died); its `LayerData<-` subsets the new layer by identity indices, a full copy; `PercentageFeatureSet()` reads through `LayerData()`, another full copy (9.3 GB each) | `Loupe2R` | nCount/nFeature/percent.mt computed directly on the matrix (identical to Seurat's); object created around an empty matrix and the counts placed in the layer, `identical()` to the plain call |

After the fixes, Python takes **1.5 min with a 13.8 GB peak footprint** and R takes **4–5 min with a 21.1 GB peak footprint**, all 1.3 M polygons included.
- **R's remaining peak:** mostly Seurat validating the 1.3 M-polygon segmentation (`new("VisiumV2")` and `[[<-` each run
  `validObject()`, ~6 KB per cell transient), with the 9.3 GB dgCMatrix resident. It is left as is, since skipping
  validation is the wrong trade, and counted in the estimate (`extra_bytes_per_cell = 6000`: 25 GB estimated).
- **Variance:** the matrix read takes 32–58 s alone, depending on what else holds memory; a
  `minimap2` job was taking 3–6 GB during the runs.
- **Estimates:** the up-front estimate gives time and memory (40 s–2.6 min, ~17 GB), with a
  warning above 75% of RAM. `read_cloupe()` alone peaks at 8.3 GB.
- **Re-check:** all nine validation files were re-run through `paper/concordance_check.py` after
  the change, and every metric is still exact.
- **Concordance script fix:** given a whole HD `outs/` tree, it now picks the official files by
  layout; it had matched the cell matrix against the 8 µm file.

## Phase 5 — Reproduction package and validation numbers (R2 #2, #3, Tables, Figures)

`Loupe2Py/paper/`:
- `00_download.sh` (public URLs + checksums), with the environment lockfile and R `sessionInfo`
- `table1_concordance.py` and `.R` (both front ends)
- `table2_benchmark.sh`, `tableS1_support_matrix.py`
- `figure1.py`, `figure2.py`, migrated from `papers/Loupe2R/scripts/`
- benchmark R scripts migrated from `Visium/Loupe2R_paper_validation/benchmarks/`
- a `run_all.sh`, and a README mapping each output to its script

Replace the Samuelson fixture with fixtures generated from public CRC and Kidney data.

- **Table 1 (redesign)**. A footnote defines each metric. Column headers give the exact sample,
  the dataset reference and the Space Ranger version (from the run metadata). Rows:
  - barcode-set equality
  - **full-matrix equality** (differing entries / nnz)
  - array row/col, labelled "by construction"
  - position **max abs diff** in px and µm, replacing correlation
  - scale factors
  - clusterings: graph-based and k-means 2–10, identical partition and labels
  - UMAP: max abs diff, and NaN set = official excluded set
  - cell polygons
  - user annotations
  - image registration: max phase-correlation offset
- **User annotations — needs you, in Loupe Browser.** On the Kidney or CRC file: add 2–3 cell
  tracks with adversarial labels, and apply a manual filter if Loupe Browser saves it. Save,
  then export Loupe Browser's own CSVs. We compare against those and inventory
  `next_index_block` for any other saved user content. The annotated file (from CC BY 4.0
  data) can go on Zenodo.
- **Table 2 (new)**. Run on CRC and Kidney, with and without the image, 3 runs (median),
  `/usr/bin/time -l` on the M1 Pro. Columns: input bytes, wall time, peak RSS. Compare:
  - the `.cloupe` against the minimal Space Ranger subset (filtered h5 + `spatial/`, plus the
    geojson for cell-seg)
  - our tools against `Load10X_Spatial(bin.size=8)`, `Read10X_h5` + `CreateSeuratObject`,
    scanpy/squidpy readers, and `spatialdata_io.visium_hd`
- **Figure 1**: regenerate after the fix.
  - Label the panels with their source files, and add scale bars.
  - Add a single-bin-scale inset at a tissue edge near the right side of the capture area,
    where the drift was worst. Draw 8 µm bin outlines on both the reconstructed native crop and
    the matching crop of the official input `.btf`.
- **Figure 2**: add Space Ranger's `tissue_hires_image.png` as a third column at the same zoom.
  Label each panel's px/bin: native 29.2, default 4, Space Ranger hires ≈2.3.

**Phase 5 results (2026-12-01):**

`Loupe2Py/paper/` holds the package: `00_download.sh` + `datasets.tsv` (33 public files, URLs, sizes,
SHA-256; tested end to end into an empty directory), `run_all.sh`, one script per output, `README.md`
mapping outputs to scripts, `env/` (pip freeze, R sessionInfo). A full `run_all.sh` on the fresh
download took ~21 min (Table 2 ~13 of them). Committed outputs: `results/*.md|tsv|json`,
`figures/*.png` (PDFs regenerated, not committed).

- **Table 1** (both front ends, Python and R computed independently, identical results):
  - CRC 8 µm and Kidney cell segmentation, Space Ranger 4.0.1. Count matrix: 0 of 9.37 G / 2.68 G
    entries differ. Positions: 0 px (CRC); centroids within 3e-11 px of shapely/GEOS centroids of the
    official polygons (Kidney). Grid indices exact. 10/10 clusterings identical. UMAP max |Δ| 1.8e-15
    (CSV round-off), NaN set = Space Ranger's omissions. 148,056/148,056 polygons vertex-identical.
  - **New row: the native image is pixel-identical to the source microscope image** (the `.btf` 10x
    publishes): 0 of 3.67 G pixels (CRC), 0 of 1.44 G (Kidney). The tiles are lossless PNG. This
    replaces the old "r = 0.79, compression" claim outright.
  - Downsampled image vs Space Ranger hires: 3.6 px (CRC), 1.8 px (Kidney) native = 0.29 / 0.25 hires px.
  - User annotations (added 2026-12-03, **Table 1b**): the public Mouse Ovary cell-seg file, annotated
    by hand in Loupe Browser 9.1.0 with hostile labels (comma, quotes, back quotes, leading and trailing
    spaces, `NA`, `TRUE`, a track named `"`, Unicode, 2 renamed clusters, a group from a filter).
    All 7 Loupe Browser CSV exports match both front ends for every cell, unlabelled cells included.
    - 2026-12-18: moved to **Supplementary Table S3** (one sentence in Results). Added `New Group`, cells
      selected by drawing on the tissue (2 clusters, 1,430 cells), exported with and without unlabelled cells:
      all 9 exports (8 tracks) match both front ends.
    - **Findings:** renamed clusters are a separate track, `<clustering> (Override)`. Saving in Loupe
      Browser 9.1.0 kept the format versions, so the version guard accepts the file. Loupe Browser also
      saved `BoolFilters`, `GeneLists` and `SpatialImageSettings`, which are not imported.
    - **Why it matters:** pandas' default `read_csv` would turn 1,845 `NA` labels into missing values.
    - **Data:** the file and exports are ours, so 10x does not host them. They are listed in
      `datasets.tsv` (group `annotated`, URL `-`), awaiting a hosting decision (Phase 6).
    - **Tests:** `LOUPE2PY_ANNOTATED_TEST_DIR` and `LOUPE2R_ANNOTATED_TEST_DIR`.
- **Table 2** (median of 3, M1 Pro, other apps open): the `.cloupe` readers are as fast as or faster
  than the standard readers, at lower peak memory, but read 7.7 GB / 3.3 GB of input vs 0.3–1.1 GB.
  - CRC: `cloupe_to_anndata()` 13.5 s / 5.6 GB vs scanpy 11.2 s / 5.5 GB and spatialdata-io 12.6 s /
    3.8 GB. `cloupe_to_seurat()` 28.6 s / 5.7 GB vs `Load10X_Spatial()` 33.6 s / 10.4 GB.
  - Kidney: all readers 3–21 s, 1.1–1.8 GB.
  - squidpy's `read.visium()` cannot read Visium HD (parquet positions); excluded and stated.
- **Table S1**: all five Visium HD files validated (incl. 3′ and 16-bit IF); four 55 µm files refused,
  everything but grid indices exact; 11 mm reads (no official output downloaded).
  2026-12-19: 11 mm file validated against its official output (all 12 Table S1 files now validated).
- **Figures**: Figure 1 adds bin-scale panels at a right-side tissue edge (source `.btf` vs
  reconstruction, 8 µm outlines; pixel-identical). Figure 2 adds Space Ranger's hires column; native
  crops via `region=`, no 3.7 Gpx assembly.
- **Fixtures/tests**: Samuelson fixture removed; `tests/fixtures/{crc_008um,kidney_cell}_expected.json`
  from Space Ranger's own files; integration tests in both repos now assert equality.
- **Core fixes found on the way**: downsampled images were stretched by the coarse level's partial
  last pixel (up to 8.9 native px at the far edge of a CytAssist image); now resized by the region's
  exact extent. Some 10x pyramids (CRC, 11 mm) depart from exact halving by up to ~1 level pixel
  themselves; Kidney and Ovary are exact. `bin_size_um` exact (from the barcode).
- **Data folder**: raw downloads moved to `Visium/Loupe2R_paper_validation/downloads/` (spatialdata-io
  trips on a tarball inside an outs dir).

## Phase 6 — Release (R2 #3)

1. Freeze the code and tag a release candidate. Regenerate everything from `paper/run_all.sh`.
2. Bump cloupe_extract, loupe2py and Loupe2R to **1.0.0** and write the NEWS entries.
3. Pin loupe2py's `cloupe_extract` git dependency (`pyproject.toml`) and Loupe2R's install
   instructions to the tag.
4. Add `CITATION.cff` (BaitBench pattern), create the GitHub releases and Zenodo DOIs, and
   state the versions and DOIs in Methods.
5. **Pin every install instruction to the final tag**, once it exists. They currently install
   from GitHub `main`:
   - `papers/Loupe2R/supplement/README.md` (Software section)
   - `Loupe2Py/paper/README.md`
   - both package READMEs and the Loupe2R vignette

   Then re-run `papers/Loupe2R/supplement/run_all.sh` and `paper/run_all.sh` against the tagged
   install.
6. **Data hosting (decided 2026-12-03):** for now, assume 10x's public CDN stays up. The
   supplement and `paper/00_download.sh` download from it and verify every file against
   `datasets.tsv` checksums. Revisit mirroring the data (~74 GB) on Zenodo later.

## Phase 7 — Manuscript and response letter

- **Reframe the motivation** (R2 #1). The main case becomes recovering Loupe Browser work
  (annotations, manual QC) and `.cloupe`-only handoffs or archives. Concede that the minimal
  Space Ranger subset is smaller and faster to load (Table 2). Note that no tool writes spatial
  `.cloupe` files, so the exchange is one-way.
- **Cite LoupeR and loupepy** and explain the difference: they write `.cloupe` files, we read
  them.
- **Correct the claims:**
  - Abstract: drop "visually indistinguishable".
  - Results: replace the r=0.79 sentence, its compression explanation and the "correctly
    registered" claim with the post-fix registration metric, and disclose the fix.
  - Discussion: replace "no loss of information" with an exact list, and "quick" with
    Table 2's numbers.
- Add the Xenium sentence, the support matrix and the retitle.
- **Methods**: versions and DOIs, exact samples, metric definitions, hardware.
- **Deliver** a `.docx` with figures, captions and true Word tables embedded, plus separate
  high-resolution figure files, as the editor asked.
  - **Conversion check (noted 2026-12-19):** `loupe2r.md` writes "max |Δ|" inside tables as
    `max \|Δ\|` (escaped pipes; 15 places, in Table 1, its footnote and Table S1). Some markdown
    viewers break the table there. In the .docx these must come out as a literal "max |Δ|"
    inside one cell, not split the row or show the backslash. Also check: double-backtick
    labels in Table S3, `^n^` superscript citations, and the `$\color{red}...$` markers (remove).
- **Response letter**, point by point. Pushback is limited to:
  - R2 #6: we narrow the scope rather than extending it.
  - R2 #1: we keep archival/handoff as a secondary use case.
  - R1: Xenium does not produce `.cloupe` files.
- **Response-letter evidence to use (R2 #4, CSV fragility):**
  - Reading Loupe Browser's own CSV export of a cell track with pandas' default
    `read_csv()` silently turns 1,845 cells labelled `NA` into missing values (Table 1b file,
    track `0001 Group`). It concedes the reviewer's point with a concrete number, and shows why
    the tools now pass labels in memory and never through a CSV.
  - The measurement is in `paper/results/table1b_python.json`
    (`pandas_default_reads_as_missing`); the supplement's claim 10 shows the plain-text reading.
- **Code changes found while writing (done before Phase 6's pin):**
  - 2026-12-10: the default image resolution is now `um_per_px = 2` (2 µm per pixel) for every
    layout, replacing `px_per_bin = 4`. The old default was 2 µm/px only on 8 µm HD bins; it was
    2.5 µm/px on cell segmentation and ~16 µm/px on 55 µm spots, coarser than Space Ranger's
    hires image there. Figure 2 titles now give µm/px and px per 8 µm bin (the reviewer asked
    for px per bin). Table 2's Kidney "with image" rows need the re-run (its image is now
    4,475 × 6,026 px, was 3,580 × 4,821). Space Ranger's hires image is capped in pixels, so it
    is finer than 2 µm/px on small captures (Mouse Ovary 0.51, HD breast IF 1.41 µm/px): don't
    claim the default beats it everywhere.

## Dependency graph and timing

- **Order:** 0 → 1 → 2 → (3 ∥ 4) → 5 → 6 → 7. Start the Phase 4 downloads and the Loupe Browser
  annotation step in week 1.
- **Week by week:**
  - wk1 (Nov 30): Phases 0–1 and 2.1–2.2
  - wk2: rest of Phase 2, Phase 4
  - wk3: Phase 3
  - wk4: Phase 5
  - wk5 (Dec 28–Jan 3): Phases 6–7
- **55 µm extension:** attempt only if Phase 4 is finished by about Dec 13.

## Verification

- **Unit tests:** `pytest cloupe_extract/tests tests/` (Loupe2Py) and `devtools::test()`
  (Loupe2R). New tests cover Deep Zoom stitch round-trip, label round-trip edge cases,
  NaN-for-excluded, and the CloupeData → AnnData / Seurat / SpatialData builders.
- **Integration tests** on the public fixtures:
  - `LOUPE2PY_TEST_DIR` / `LOUPE2R_TEST_DIR` / `LOUPE2R_CELLSEG_TEST_DIR`
  - acceptance: 0 differing matrix entries; position max abs diff = 0 (float64 now); UMAP NaN
    set = barcodes missing from the official `analysis/umap/.../projection.csv`; cluster
    partitions identical; polygon vertices identical
- **Image:** the max phase-correlation offset between the reconstruction and the official input
  `.btf` (9-point grid) drops from ~79–127 px to ≤1 px.
- **Reproduction:** `paper/run_all.sh` from a clean download regenerates every table and figure,
  and the numbers match the manuscript.
