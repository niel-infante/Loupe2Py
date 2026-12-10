# Loupe2Py

Import 10x Genomics `.cloupe` files (including Visium HD) into [squidpy](https://squidpy.readthedocs.io/)-ready [AnnData](https://anndata.readthedocs.io/) objects.

R/Seurat user? See the companion package, [**Loupe2R**](https://github.com/niel-infante/Loupe2R). Looking for the full function list (including internal, unexported functions)? See [`REFERENCE.md`](REFERENCE.md).

squidpy has no object type of its own — it operates directly on `AnnData`, following the same `.obsm['spatial']` / `.uns['spatial'][library_id]` convention [scanpy](https://scanpy.readthedocs.io/) established. `Loupe2Py` extracts the count matrix, spatial coordinates, tissue image, UMAP embedding, and Space Ranger cluster labels from a `.cloupe` file and assembles an `AnnData` object in that convention, ready for squidpy's spatial analysis functions directly.

This is the Python sibling of [Loupe2R](https://github.com/niel-infante/Loupe2R), which does the same job for Seurat. Both are built on the same underlying `.cloupe`-parsing core.

**Read [Limitations & Risks](#limitations--risks) before using this on anything you plan to publish.** This package parses an undocumented, proprietary file format via [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract), which wraps an unofficial, reverse-engineered parser (vendored — see [Credits](#credits)). It has been validated carefully on real data (see [Validation](#validation) below), but it is not a substitute for 10x Genomics' own SpaceRanger output when that's available.

## Installation

```bash
pip install git+https://github.com/niel-infante/Loupe2Py.git
```

No separate install step for the `.cloupe` parser — `pip install` above pulls in [`cloupe_extract`](cloupe_extract/) (which vendors the parser itself, see [Credits](#credits)) automatically as a dependency, unlike Loupe2R, where you install `cloupe_extract` yourself since R packages can't declare a Python dependency.

## Quick start

```python
from loupe2py import cloupe_to_anndata

adata = cloupe_to_anndata("path/to/sample.cloupe")

import squidpy as sq
sq.gr.spatial_neighbors(adata)
sq.pl.spatial_scatter(adata, color="total_counts")
```

### SpatialData: cell outlines and the full-resolution image

`AnnData` holds one point per barcode and one downsampled image. `cloupe_to_spatialdata()` keeps the geometry the `.cloupe` file actually contains, as a [SpatialData](https://spatialdata.scverse.org/) object:
- **Shapes:** for cell-segmentation files, the exact cell polygons, coordinate-for-coordinate Space Ranger's own `cell_segmentations.geojson`. For binned files, exact bin outlines.
- **Image:** the full-resolution tissue image as a multiscale pyramid, read lazily, tile by tile, from the file's own image pyramid. A multi-gigapixel image costs nothing until you look at part of it.
- **Table:** the same `AnnData`, annotating the shapes.

```bash
pip install "loupe2py[spatialdata] @ git+https://github.com/niel-infante/Loupe2Py.git"
```

```python
from loupe2py import cloupe_to_spatialdata

sdata = cloupe_to_spatialdata("path/to/sample_cell.cloupe")
sdata                      # images: <lib>_full_image; shapes: <lib>_cell_segmentations;
                           # tables: cell_segmentations (or <lib>_square_008um / square_008um)
```

Element names follow `spatialdata_io.visium_hd()`, the scverse reader for Space Ranger's own `outs/`. On the public Kidney sample the two give identical results: all 148,056 cell polygons exactly equal, and 0 differing count entries.

The image is read from the `.cloupe` file on demand, so keep the file where it is while you use the image, or `sdata.write(...)` to make a self-contained copy.

## Supported data

Tested against public 10x Genomics samples, each compared with Space Ranger's own output for the same run (full count matrix, barcodes, positions, grid indices, spot/bin size, UMAP, clusterings). Details and numbers: Supplementary Table S1 of the paper ([`paper/results/tableS1.md`](paper/results/tableS1.md)), regenerated from the public data by `paper/run_all.sh`.

| Data | Status | Checked on (public sample, Space Ranger) |
|---|---|---|
| Visium HD, binned (2/8/16 µm), H&E | **Supported**: everything exact | Human Colorectal Cancer FFPE, 4.0.1 |
| Visium HD, cell segmentation | **Supported**: everything exact, cell polygons vertex-identical | Human Kidney FFPE, 4.0.1 |
| Visium HD 3′, binned and cell segmentation | **Supported**: everything exact | Mouse Ovary, 4.1.0 |
| Visium HD with multichannel immunofluorescence (16-bit) | **Supported**: everything exact; the image is the colour composite Loupe Browser shows | Human Breast Cancer FFPE, 3.1.2 |
| Large Visium HD (11 mm, 1.3 M cells, 773 M nonzero counts) | **Reads**: `cloupe_to_anndata()` 1.5 min, 14 GB peak memory; `cloupe_to_seurat()` 4–5 min, 21 GB, including all cell polygons (M1 Pro laptop, 32 GB RAM) | Human Colon Cancer Fresh Frozen, 4.1.0 |
| Standard Visium, 55 µm spots: v1 slides (H&E, FFPE IF), CytAssist 6.5 mm (V4) and 11 mm (V5) slides, gene and gene + protein | **Supported**: everything exact, including `array_row`/`array_col`. Standard barcodes don't encode the spot grid, but each slide type has one fixed barcode → grid layout; it comes from a table built from one public sample per type, and another sample of each type was held out to validate it. That covers every standard Visium slide type; a file whose barcodes match no table is refused (`UnsupportedLayoutError`) | Adult Mouse Brain 1.1.0 and Mouse Brain FFPE IF 1.3.0 (v1); CytAssist Human Breast Cancer FFPE 2.0.0, and with protein 2.1.0 (V4); CytAssist 11 mm Human Kidney FFPE and Human Lung Cancer FFPE, 2.0.1 (V5) |
| Loupe Browser annotations (cell tracks, renamed clusters) | **Supported**: labels identical to Loupe Browser's own CSV export, including commas, quotes, unicode, `NA`/`TRUE` and leading/trailing spaces. Saved filters and gene lists are stored in the file but not imported | Mouse Ovary cell segmentation (4.1.0), annotated in Loupe Browser 9.1.0 |
| `spaceranger aggr` (several libraries in one file) | **Refused** (`UnsupportedLayoutError`): only one image and spatial frame would be read. aggr doesn't support Visium HD | — |
| Xenium | **Not applicable**: Xenium Onboard Analysis writes no `.cloupe` file | — |
| Single-cell (Cell Ranger) `.cloupe` | **Not supported yet**: in a scoping test the count matrices of Cell Ranger 3.0 and 6.1, ATAC 2.0 and ARC 2.0 files read exactly, but the objects are still built as spatial ones and most of these files' format versions are refused. See [`improvements/cellranger-nonspatial.md`](https://github.com/niel-infante/Loupe2Py/blob/main/improvements/cellranger-nonspatial.md) | pbmc_1k_v3, pbmc_1k_protein_v3, 10k_PBMC_3p_nextgem_Chromium_X, atac_pbmc_500_nextgem, pbmc_granulocyte_sorted_3k (not validated) |

Files with internal format versions outside the tested set are refused before anything is read (`UnvalidatedFormatVersionError`; see [Limitations](#limitations--risks)).

## What this does and does not do

- Extracts counts, spatial coordinates, the tissue image, UMAP/other embeddings (`obsm['X_<name>']`), Space Ranger clusterings (`obs['sr_<name>']`), and any user-created Loupe Browser cell tracks. Labels come through exactly as stored, commas and leading zeros included; checked against Loupe Browser 9.1.0's own export. Clusters renamed in Loupe Browser come as Loupe Browser stores them: a separate track `<clustering> (Override)`, next to the `sr_` column, which keeps Space Ranger's names.
- Keeps the cell-segmentation polygons and the full-resolution image with `cloupe_to_spatialdata()` (see above). Plain `AnnData` has no slot for polygons, so `cloupe_to_anndata()` gives one centroid per cell.
- Captures **one** bin resolution per `.cloupe` file — see the multi-resolution note below.
- Reflects whatever default, unfiltered pipeline output Loupe Browser was showing — not your own QC, filtering, or normalization choices.

## Limitations & Risks

**The `.cloupe` format is proprietary and undocumented.** It's a custom binary container (JSON header + byte-offset index, not SQLite) with no public spec. `Loupe2Py` depends on [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract) for the actual parsing, which vendors [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe), an unofficial, reverse-engineered tool with no version-compatibility guarantees across Loupe Browser/CellRanger/SpaceRanger releases. Every extraction checks the file's internal format-version fields against a known-tested set. By default, a file reporting an unrecognized version raises `cloupe_extract.UnvalidatedFormatVersionError` before anything is extracted — the parser may well still be correct, but that hasn't been checked, so `cloupe_to_anndata()`/`extract_cloupe()` refuse to guess silently. Pass `version_check=False` to proceed anyway (a warning is printed and the file is extracted); you're then responsible for independently verifying the result. When extraction does proceed, the detected versions are available via `adata.uns['cloupe_format_info']`; if it instead raises, the specific unvalidated version(s) are listed directly in the exception message (`format_info.json` is also written to `outdir` first, but won't survive past the exception under the default auto-cleaned temp directory — pass `outdir`/`keep_files=True` if you want it to persist).

**The tissue image is reconstructed at a caller-controlled resolution, not always native.** `cloupe_to_anndata()`'s `um_per_px` (default `2.0`) sets it in microns per pixel, the same for every data layout. A large Visium HD capture area's native resolution can run into several billion pixels — confirmed directly to crash Pillow (its own decompression-bomb guard) and, downstream, `Loupe2R`'s R-side image loading — so native resolution is not the default. Pass `um_per_px=None` for full native resolution, or use `cloupe_to_spatialdata()`, which keeps the native image as a lazily read multiscale pyramid at no memory cost. `adata.uns['spatial'][lib]['scalefactors']['tissue_hires_scalef']`/`['tissue_lowres_scalef']` give the real resize ratio. Space Ranger's own `tissue_hires_image.png` is capped in pixels (6000 px on the long side for Visium HD, 2000 for standard Visium), so its resolution varies: 0.5–5.7 µm per pixel on the public samples checked. Before 1.0.0 the parameter was `px_per_bin` (pixels per bin; default 4).

**Loupe-derived annotations reflect default, unfiltered pipeline output, not your own analysis.** In [satijalab/seurat#9269](https://github.com/satijalab/seurat/issues/9269), a Seurat maintainer cautions that data exported from Loupe Browser reflects only the default parameters SpaceRanger/CellRanger ran with — no manual QC, filtering, or normalization decisions are captured. This applies regardless of which downstream framework you're targeting. Treat `sr_*` clusterings as exploratory defaults, not a substitute for your own analysis.

**A `.cloupe` file cannot represent Visium HD's full multi-resolution structure — and squidpy itself has no native answer for that either.** squidpy's own maintainers redirect Visium HD users to a different scverse package, [`spatialdata`](https://spatialdata.scverse.org/), for genuine multi-resolution work; plain `AnnData` (what this package and `squidpy.read.visium()` both produce) only ever represents one bin resolution. `cloupe_to_anndata()` matches that same scope — one `.cloupe` file, one resolution. If you need multiple resolutions combined, that's a `spatialdata`-shaped problem this package doesn't attempt to solve.

**Every `.cloupe` file's count matrix carried 2 bogus "genes" with inflated totals until 0.2.1.** The `.cloupe` format itself appends synthetic `type_sum_<FeatureType>`/`genome_sum_<Reference>` rows to the `Matrices` section — each holding a barcode's *entire* total for that category, not a real gene's count. `extract_cloupe()`/`cloupe_to_anndata()` wrote these out as if they were ordinary genes, which inflated `total_counts`/`percent.mt`-style metrics (3x, for the common single-feature-type/single-genome case) and added 2 meaningless entries to `.var`. Fixed in 0.2.1 — see `NEWS.md`. Re-extract if you used an earlier version; the real per-gene counts themselves were always correct, only these 2 extra rows were the problem.

**Visium HD's cell-segmentation output uses the file's exact cell boundary data for position.** SpaceRanger 4.0+ can process a Visium HD run in two ways — binned (square bins at a chosen resolution) or cell-segmentation mode (transcripts assigned to individual cells via image-based nucleus/cell segmentation) — each producing its own separate `.cloupe` file; cell segmentation is a Visium HD analysis mode, not a separate non-HD product. Binned-mode barcodes encode their own exact grid position (see [Validation](#validation)); cell-segmentation-mode barcodes don't use that convention. Since 0.2.2, position is computed as the true area centroid of each cell's embedded polygon boundary (`CellSegs.GeoJSON`) — confirmed coordinate-for-coordinate identical to SpaceRanger's own segmented output — which matches official ground truth exactly. Earlier versions averaged a coarser rectangular approximation of the cell mask instead (kept today only as a fallback for the rare barcode without polygon data): 0.1.1 fixed a real bug in that averaging (`Centers` read with the wrong array layout, scrambling ~30-40% of cells onto a diagonal), and 0.2.2 replaced the averaging approach itself, which still had a small residual (~2 µm) even once correctly read. `array_row`/`array_col` are unconditionally `(0, 0)` for cell-segmentation-mode `.cloupe` files — there's no fixed grid for individual cells to round to — which doesn't affect plotting (that uses the real pixel coordinates) but is worth knowing if you read those columns directly.

**Prefer official SpaceRanger output when you have it — but note `squidpy.read.visium()` itself can't read modern Visium HD directories.** Confirmed directly against a real sample: `squidpy.read.visium()` (as of squidpy 1.8.2) only looks for `spatial/tissue_positions.csv` (or the older `tissue_positions_list.csv`), but current SpaceRanger HD output writes `spatial/tissue_positions.parquet` instead — `squidpy.read.visium()` raises `FileNotFoundError` outright on a real, current HD `outs/` directory. This is consistent with squidpy's own maintainers pointing HD users at `spatialdata` instead (see above), and is why this package's own validation (below) reads the official `.h5`/`.parquet` files directly rather than through `squidpy.read.visium()`.

### What a `.cloupe` file can't give you

Even for common cases, `.cloupe` doesn't carry everything in a full SpaceRanger output tree. Confirmed directly against real files:

| Not in `.cloupe` | What it's for |
|---|---|
| Raw (unfiltered) count matrix | Ambient-RNA correction, background-signal QC, custom re-filtering — `.cloupe`'s barcode set matches SpaceRanger's *filtered* matrix only |
| Molecule-level data (`molecule_info.h5`) | Per-UMI/per-read records for saturation analysis |
| Aligned reads (`possorted_genome_bam.bam`) | Variant calling, allele-specific expression, splice-junction/isoform analysis |
| Probe-level data (`probe_set.csv`, `raw_probe_bc_matrix.h5`) | Anything where gene-level aggregation is inappropriate (probe-based/FFPE chemistry) |
| `feature_slice.h5` | HD-specific rasterized per-gene expression image data |
| `barcode_mappings.parquet` | The exact HD bin-to-bin crosswalk (which 2 µm bins compose which 8 µm bin) — `combine_cloupe_bins()` (Loupe2R) merges resolutions as independent assays with no containment relationship between their bins, a practical but less precise substitute |
| Additional image products (`cytassist_image.tiff`, `aligned_fiducials.jpg`, `detected_tissue_image.jpg`) | Redoing tissue detection or checking fiducial-alignment quality |
| Full QC/metrics reporting (`web_summary.html`, `metrics_summary.csv`) | The `.cloupe` sections that would carry this (`Metrics`, `Analyses`) exist in the format but are confirmed empty in every real file checked — not partially present, genuinely absent |
| Differential expression / PCA tables | Confirmed absent, not just unextracted — the `Analyses` section contains only a null placeholder entry in every file checked |

## Credits

The hard part — reverse-engineering the proprietary `.cloupe` binary format at all (the header layout, byte-offset index block, matrix/projection encoding, and tiled image storage) — is not this package's work. It's [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe), written by **Martin Prete** and **Nithin Mathew Joseph** of the Wellcome Sanger Institute's Cellular Genetics Informatics (cellgeni) team, AGPL-3.0 licensed. A pinned copy is vendored directly into [`cloupe_extract`](cloupe_extract/), the extraction core `Loupe2Py` depends on, at `cloupe_extract/src/cloupe_extract/_vendor/cloupe.py` (see that file's header for the exact commit) rather than kept as an external dependency, to eliminate a class of path-configuration bugs and pin an exact, tested parser version. Full license text: [`THIRD_PARTY_LICENSES/cellgeni-cloupe-AGPL-3.0.txt`](THIRD_PARTY_LICENSES/cellgeni-cloupe-AGPL-3.0.txt).

**Note:** vendoring this AGPL-3.0 code makes `cloupe_extract` a combined work under AGPL-3.0 terms, and `Loupe2Py` depends on it inseparably in practice (there's no meaningful way to use `Loupe2Py` without it), so `Loupe2Py` is itself licensed **AGPL-3.0-or-later** too — see [License](#license) below.

Also indebted to the [scverse](https://scverse.org/) ecosystem ([AnnData](https://anndata.readthedocs.io/), [scanpy](https://scanpy.readthedocs.io/), [squidpy](https://squidpy.readthedocs.io/)) for the conventions and reference outputs this package's Visium HD support was validated against, and to [10x Genomics' SpaceRanger](https://www.10xgenomics.com/support/software/space-ranger) for the official output used as ground truth (see [Validation](#validation)).

## Validation

`cloupe_to_anndata()` and `cloupe_to_spatialdata()` were compared with the official Space Ranger
output of two public 10x Genomics Visium HD samples (Space Ranger 4.0.1): what the functions
return against Space Ranger's own files for the same run, read independently (the HDF5 matrix,
`tissue_positions.parquet`, `cell_segmentations.geojson`, `analysis/`). Every check is exact:

| Check | Colorectal Cancer, 8 µm bins | Kidney, cell segmentation |
|---|---|---|
| Barcodes | identical set (516,880) | identical set (148,056) |
| Count matrix | 0 of 9.37 billion entries differ | 0 of 2.68 billion entries differ |
| Pixel positions | identical | cell centroids = centroids of the official polygons (≤ 1e-10 px) |
| `array_row`/`array_col` | identical | none (cells are not on a grid) |
| Cell polygons | — | 148,056 of 148,056 vertex-for-vertex identical |
| Graph-based and k-means (K = 2–10) clusterings | 10 of 10 identical | 10 of 10 identical |
| UMAP | identical to the CSV's precision | identical to the CSV's precision |
| Full-resolution tissue image vs. the source image given to Space Ranger | 0 of 3.67 billion pixels differ | 0 of 1.44 billion pixels differ |

The grid indices are exact because Visium HD barcodes state them (`s_008um_00269_00526-1` is
row 269, column 526), and `cloupe_extract` parses that rather than rounding pixel coordinates.
Barcodes Space Ranger excluded from its secondary analysis (517 on the colorectal sample) get
missing UMAP coordinates and cluster labels, flagged in `sr_in_secondary_analysis`, exactly
matching their absence from Space Ranger's `analysis/` files. The native tissue image is stored
losslessly in the `.cloupe`; the downsampled image the functions embed by default is a resampled
copy of it (see [Supported data](#supported-data) for other data types).

Every number here is regenerated from the public data by the paper's reproduction package
([`paper/`](https://github.com/niel-infante/Loupe2Py/tree/main/paper) in Loupe2Py:
`00_download.sh` fetches and verifies the data, `run_all.sh` rebuilds the tables and figures).

The same comparisons run as opt-in tests: `LOUPE2PY_TEST_DIR=<data>/crc_dataset` and
`LOUPE2PY_CELLSEG_TEST_DIR=<data>/kidney_cellseg pytest tests/`.

## License

AGPL-3.0-or-later (see `LICENSE`). This package depends on `cloupe_extract`, which vendors AGPL-3.0 code ([Credits](#credits) above) directly into its own source — under AGPL-3.0's terms that makes `cloupe_extract` a combined work, and `Loupe2Py` inherits the same license as a practical matter, since it's not usable without `cloupe_extract`. `THIRD_PARTY_LICENSES/` contains the full license text for the vendored code specifically.
