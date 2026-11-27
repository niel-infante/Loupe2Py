# `spaceranger aggr` files: multiple libraries in one `.cloupe`

Scoped 2026-11-27. **Status: future work — revision plan is detect-and-refuse.**

Reviewer 2 (#6) asked whether `spaceranger aggr` output works. An aggr `.cloupe` combines
several libraries: barcodes carry `-1`, `-2`, … suffixes, and each library has its own tissue
image and spatial frame.

## Now

`extract_cloupe()` assumes exactly one of everything. It takes `SpatialImageTiles[0]`, one
`Spatial` projection, one scale-factor set, and one `library_id`. On an aggr file it would
silently stitch only the first image and put every library's spots in one coordinate frame.

## Revision plan (roadmap Phase 4)

Build a real aggr file: a public one if one exists, otherwise two public CytAssist samples
aggregated with spaceranger 4.1.0 on the HPC. Record how the file lays out per-library spatial
data. Then add an explicit refusal: if there is more than one tile set, or more than one
barcode suffix, raise with a message naming aggr. No silent first-library-only output.

## Proposed (future)

Split on the barcode suffix. In AnnData, use one `uns['spatial'][library_id]` entry per library,
with `obs['library_id']` from the suffix, matching scanpy's multi-sample convention. In Seurat,
use one image per library. In SpatialData, use one coordinate system per library. Validate
against each input library's own `outs/`.

## Trigger

A user with aggr `.cloupe` files, or the test in Phase 4 shows the layout is simpler than
expected.
