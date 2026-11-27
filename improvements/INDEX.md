# Future Improvements

Covers `cloupe_extract`, `loupe2py`, and the sibling R package `Loupe2R`. The shared core lives
in this repo, so its improvements log does too.

**[Paper revision roadmap](paper-revision-roadmap.md)** — governing document for the JBT
revision (due 2027-01-04): both reviewers' comments mapped to eight phases of work, the
decisions behind them, and the per-phase status. Read it first. The entries below are design
sketches for work outside or beyond it.

- [Standard Visium 55 µm support](standard-visium-55um.md) — v1/CytAssist spot files: recover array_row/col by fitting the hex spot lattice (barcodes don't encode position), plus 55 µm spot diameter and the image differences **(future work; attempt only if roadmap Phase 4 is done by ~Dec 13)**
- [`spaceranger aggr` support](aggr-support.md) — multiple libraries, images and spatial frames in one `.cloupe`; the revision only detects and refuses these **(future work)**
- [Upstream the parser speed-up](upstream-cellgeni-frombuffer.md) — offer the `np.frombuffer` decode to cellgeni/cloupe and shrink our vendored divergence **(after the revision)**
- [Loupe2R integer image array](r-integer-image-array.md) — store the tissue image as integer 0–255 instead of double to halve R-side memory; plot rendering not yet verified **(possible future thought)**
