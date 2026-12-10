# Future Improvements

Covers `cloupe_extract`, `loupe2py`, and the sibling R package `Loupe2R`. The shared core lives
in this repo, so its improvements log does too.

**[Paper revision roadmap](paper-revision-roadmap.md)** — governing document for the JBT
revision (due 2027-01-04): both reviewers' comments mapped to eight phases of work, the
decisions behind them, and the per-phase status. Read it first. The entries below are design
sketches for work outside or beyond it.

- [Standard Visium 55 µm support](standard-visium-55um.md) — v1/CytAssist spot files: everything already reads exactly except array_row/col; those are a fixed barcode → grid map per slide type, recovered exactly from per-slide-type tables built from public data **(DONE 2026-12-03 for every standard Visium slide type: v1, CytAssist 6.5 mm and 11 mm)**
- [Loupe Browser filters and gene lists](loupe-browser-filters-genelists.md) — Loupe Browser saves filters (as rules, not cell sets) and gene lists into the `.cloupe`; importing the rule text and the lists is small, evaluating filters needs their undocumented semantics **(future work, after the revision)**
- [Non-spatial `.cloupe` files](cellranger-nonspatial.md) — Cell Ranger (gene expression, antibody, ATAC, ARC) matrices already read exactly; worth building around the LoupeR → Loupe Browser → R round trip, not as a reader for Cell Ranger output **(future work, after the revision)**
- [Full-resolution image of a selected region](fullres-image-region.md) — the whole native image is prohibitive (CRC 4.5 min, 38 GB); a 1 mm window takes 0.5 s and 0.3 GB. The core already does it (`stitch_image(region=)`) and SpatialData already exposes it lazily; AnnData and Seurat need a front-end function **(future work, after the revision)**
- [`spaceranger aggr` support](aggr-support.md) — multiple libraries, images and spatial frames in one `.cloupe`; the revision only detects and refuses these **(future work)**
- [Upstream the parser speed-up](upstream-cellgeni-frombuffer.md) — offer the `np.frombuffer` decode to cellgeni/cloupe and shrink our vendored divergence **(after the revision)**
- [Loupe2R integer image array](r-integer-image-array.md) — store the tissue image as integer 0–255 instead of double to halve R-side memory; plot rendering not yet verified **(possible future thought)**
