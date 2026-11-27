# cloupe_extract

Shared `.cloupe` extraction core underlying both [`loupe2py`](https://github.com/niel-infante/Loupe2Py) (Python, builds `AnnData` objects) and [`Loupe2R`](https://github.com/niel-infante/Loupe2R) (R, builds `Seurat` objects via `reticulate`). Not meant to be installed directly by end users — install `loupe2py` or `Loupe2R` instead, which depend on this package automatically.

Parses a `.cloupe` file — 10x Genomics' proprietary, undocumented format for Loupe Browser. `read_cloupe()` returns everything in memory as a `CloupeData`: count matrix, barcodes, features, spatial positions, tissue image, embeddings, Space Ranger clusterings, and Loupe Browser cell tracks with labels exactly as stored. `extract_cloupe()` writes the same data as generic, SpaceRanger-convention-like files. Framework-agnostic: no knowledge of `AnnData` or `Seurat` itself.

On the public 10x Visium HD CRC sample (217 M nonzero counts) on an M1 Pro laptop, a full import takes about 18 s including the tissue image (`loupe2py`, 5.5 GB peak) or 45 s (`Loupe2R`, 7.5 GB). Through 0.4.0 the downstream packages went through intermediate text files, and the same import took about 11 minutes. It prints an up-front time estimate and per-step timings.

Built on a vendored, pinned copy of [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe) (Wellcome Sanger Institute, Cellular Genetics Informatics) in `src/cloupe_extract/_vendor/cloupe.py` — see [Loupe2Py's README](https://github.com/niel-infante/Loupe2Py#credits) for full credits, licensing rationale, and validation details, which cover this package too.

By default, `read_cloupe()`/`extract_cloupe()` raise `UnvalidatedFormatVersionError` and extracts nothing if a file reports an internal `.cloupe` format version outside the known-tested set — the parser may well still handle it correctly, but that hasn't been checked, and this package would rather refuse than guess silently. Pass `version_check=False` to proceed anyway (a warning is printed instead); you're then responsible for independently verifying the result.

The tissue image is reconstructed at a caller-controlled resolution, not always native. `extract_cloupe()`'s `px_per_bin` (default `4.0`) sets the target resolution as output pixels per finest-grid bin (or nominal 10µm cell for cell-segmentation-mode files) — a large capture area's native resolution can run into several billion pixels, enough to crash both Pillow (its own decompression-bomb guard) and downstream R consumers reloading the saved PNG, so native resolution is no longer the default. Pass `px_per_bin=None` to opt back into full native-resolution reconstruction.

## License

AGPL-3.0-or-later (see `LICENSE`) — this package vendors AGPL-3.0 code directly (`cellgeni/cloupe`), which makes the combined work AGPL-3.0 under that license's terms. `THIRD_PARTY_LICENSES/` contains the full license text for the vendored code specifically.
