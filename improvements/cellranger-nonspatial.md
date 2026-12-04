# Non-spatial `.cloupe` files (Cell Ranger, LoupeR round trip)

Scoped 2026-12-04 on five public 10x files. **Status: future work, after the revision**
(decided 2026-12-04). It stays out of the paper and out of Table S1. At most the paper says
in one line that the core also reads Cell Ranger count matrices.

## Why it's lower priority than the spatial case

Cell Ranger output is easy to read without us. `filtered_feature_bc_matrix.h5` is one file,
read in one line (`Read10X_h5()`, `sc.read_10x_h5()`): no image, scale factors, bins or
segmentation. "The `.cloupe` is easier to read than the pipeline output" is therefore not
true for single-cell.

The real use case is a **round trip**:

1. An analyst exports a Seurat or AnnData object to `.cloupe` with 10x's LoupeR or with
   loupepy.
2. A biologist labels cell types or regroups cells in Loupe Browser.
3. The analyst wants those labels back.

Loupe Browser's own CSV export already covers this in a few lines of code. Our value would
be exact labels and no manual export step. Build this if users ask for it, and frame it
around the LoupeR round trip.

## What already works (tested 2026-12-04)

The core reader handles non-spatial files with no code changes. Matrices were compared with
`read_cloupe(..., version_check=False, layout_check=False)` against 10x's own
`filtered_*_bc_matrix.h5`.

| File (public 10x) | Pipeline | Format versions (container / projection) | Result |
|---|---|---|---|
| pbmc_1k_v3 | Cell Ranger 3.0, gene expression | 3.0.0 / 1.0.0 | 0 of 2,498,225 entries differ; graph-based partition identical |
| pbmc_1k_protein_v3 | Cell Ranger 3.0, gene expression + antibody | 3.0.0 / 1.0.0 | 0 of 1,409,367 differ, both feature types |
| 10k_PBMC_3p_nextgem_Chromium_X | Cell Ranger 6.1 | 5.1.0 / 4.1.0 | 0 of 27,164,608 differ; partition identical; UMAP max abs diff 2e-15 |
| atac_pbmc_500_nextgem | Cell Ranger ATAC 2.0 | 5.0.0 / 4.1.0 | peaks: 0 of 4,093,269 differ (vs peak h5); motifs: 0 of 334,084 differ (vs tf h5) |
| pbmc_granulocyte_sorted_3k | Cell Ranger ARC 2.0 | 5.0.0 / 4.1.0 | gene expression + peaks: 0 of 24,511,186 differ |

Notes from the tests:

- **Layout:** every file is detected as `non_spatial`.
- **Version guard:** Cell Ranger 6.1 already passes by default. The others are refused only
  for untested versions: container 3.0.0 and 5.0.0, projection 1.0.0.
- **Speed:** the Seurat build of the 12k-cell Cell Ranger 6.1 file took 7 s.
- **Provenance:** Cell Ranger files have `Runs[0].Metadata = None`, so there is no pipeline
  version. Provenance holds only the sample name and description.

## Work, if picked up

1. **Validate and allow (about half a day).**
   - Add the samples to `paper/datasets.tsv`, and add an opt-in integration test like
     `test_integration_spots.py`.
   - Add the versions to `_TESTED_VERSIONS`.
   - **Gap:** we still need a recent Cell Ranger file (7–10, `cellranger multi`
     `per_sample_outs/.../sample_cloupe.cloupe`). Recent files are the common case. The 10x
     dataset pages rate-limited automated fetches, so get the URL by hand.
2. **Single-cell-appropriate front ends (about 1 day).**
   - **Problem:** today a non-spatial file gives an assay named "Spatial", "spots" wording,
     empty `in_tissue`/`array_*`/`pxl_*` columns, an empty `uns["spatial"]`, and a "no
     tissue image" warning (R).
   - **Fix:** use a default `RNA` assay and "cells" wording, and drop the spatial fields when
     `has_spatial` is False.
   - **Decide:** whether antibody features go into a separate `ADT` assay, as `Read10X` does.
     AnnData keeps one matrix with `feature_types`, which we already do.
3. **LoupeR and loupepy files (this is the motivating case).**
   - **Not tested:** the `loupeR` installed on the dev machine is an old local package that
     only has `cloupe_to_seurat`, not 10x's writer.
   - **Test:** install 10x's LoupeR (it needs its `louper` binary and a EULA, which the user
     accepts), then round-trip:
     1. Seurat → `.cloupe`
     2. annotate in Loupe Browser
     3. `cloupe_to_seurat()`
     4. compare to the original object plus the labels.
   - **Format versions:** expect different ones from Cell Ranger's.
   - **Xenium:** this route is also the only Xenium → `.cloupe` path; see Reviewer 1 in the
     roadmap.
4. **ATAC and multiome done properly (about 2–4 days).**
   - **Problem:** peaks, motifs and gene expression currently land in one matrix. The values
     are exact, but the structure is wrong for downstream tools.
   - **Fix:** split by feature type: MuData in Python; Signac `ChromatinAssay` + motif assay in
     R.
   - **Limit:** the file holds only a `FragmentsIndex` (an index into the fragments file),
     not the fragments themselves. Coverage plots still need the original
     `fragments.tsv.gz`.
   - **Stored, not yet exposed:**
     - `CellDataTables` "MotifZScore": 746 motifs × cells, chromVAR-style.
     - `PeakLocations`.
     - `FeatureLinkages` (ARC).
     - `GeneAnnotations` / `TranscriptAnnotations`.
     - Per-gene peak sums, `nearby_gene_sum_*` / `promoter_sum_*` (42–46k rows):
       `exclude_synthetic_totals` drops these today. Keep dropping them from counts, but
       consider exposing them as a separate gene-activity-like layer.
   - **Projection names:** these are prefixed by modality (`gex_umap`, `atac_umap`), and so
     are the clusterings ("GEX Graph-based"); keep them as they are.
5. **`cellranger aggr` (small).**
   - **Problem:** multi-library files are refused by `_LAYOUT_REFUSALS["multi_library"]`.
     That refusal exists because of the image and spatial frame, which non-spatial files
     don't have.
   - **Fix:** for `non_spatial`, allow the file and add a per-barcode library ID from the
     suffix.
   - **Need:** a public aggr `.cloupe` to validate against. See also
     [aggr-support.md](aggr-support.md).
6. **Loupe Browser annotations on a single-cell file.** Same code path as the spatial case,
   but it needs an annotated single-cell file to validate; see
   [loupe-browser-filters-genelists.md](loupe-browser-filters-genelists.md).

**Out of scope:** V(D)J `.vloupe` files, which use a different format.

## Test data

10x URLs, all `https://cf.10xgenomics.com/samples/...`:

- `cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_{cloupe.cloupe,filtered_feature_bc_matrix.h5,analysis.tar.gz}`
- `cell-exp/3.0.0/pbmc_1k_protein_v3/pbmc_1k_protein_v3_{cloupe.cloupe,filtered_feature_bc_matrix.h5}`
- `cell-exp/6.1.0/10k_PBMC_3p_nextgem_Chromium_X/10k_PBMC_3p_nextgem_Chromium_X_{cloupe.cloupe,filtered_feature_bc_matrix.h5,analysis.tar.gz}`
- `cell-atac/2.0.0/atac_pbmc_500_nextgem/atac_pbmc_500_nextgem_{cloupe.cloupe,filtered_peak_bc_matrix.h5,filtered_tf_bc_matrix.h5}`
- `cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_{cloupe.cloupe,filtered_feature_bc_matrix.h5}`
