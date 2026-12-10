# loupe2py function reference

Every function in the package, public and internal. If you're calling something from outside the package, use only the **Public API** section — everything under **Internal** can change or disappear without notice and isn't part of any compatibility guarantee, even the entries that aren't underscore-prefixed (Python doesn't enforce privacy the way R's export list does — "not in `__all__`" is the actual signal here, not the name).

## Public API

In `loupe2py.__all__`, importable as `from loupe2py import ...`, stable.

### `cloupe_to_anndata()`

```python
cloupe_to_anndata(
    cloupe_path,
    library_id=None,
    include_image=True,
    outdir=None,
    keep_files=False,
    version_check=True,
    um_per_px=2.0,
    layout_check=True,
)
```

Imports one `.cloupe` file — Visium HD, in either binned or cell-segmentation mode — into a squidpy-ready `AnnData` object, following the same `obsm['spatial']` / `uns['spatial'][library_id]` convention `scanpy`/`squidpy` use. Calls `read_cloupe()` internally (entirely in memory, no intermediate files), then builds:
- the count matrix, as `layers["counts"]` plus the working `.X`;
- `obs`: library identity, QC metrics, `array_row`/`array_col`, Space Ranger clusterings as `sr_`-prefixed categoricals with categories in the file's own order, `sr_in_secondary_analysis`, and user cell tracks as categoricals with labels exactly as stored (clusters renamed in Loupe Browser come as the track `<clustering> (Override)`, next to the `sr_` column, which keeps Space Ranger's names);
- `var`;
- `obsm['spatial']` (full float64 precision) and `obsm['X_<name>']` for other embeddings;
- `uns['spatial'][library_id]` (images, scale factors).

It also stashes `bin_size_um`, `cloupe_format_info` and `cloupe_provenance` in `uns`. Barcodes Space Ranger excluded from secondary analysis have NaN embeddings and NaN cluster labels.

- `cloupe_path` — path to the `.cloupe` file.
- `library_id` — identifier for this sample; becomes the `uns['spatial']` key and `obs['library_id']`. Defaults to the `.cloupe` filename with its extension stripped.
- `include_image` — whether to reconstruct and embed the tissue image.
- `outdir`, `keep_files` — optionally also write the extracted data as files (see `extract_cloupe()`). `outdir` writes them there. `keep_files=True` with no `outdir` writes them to a new temporary directory and keeps it. Neither is needed to build the object.
- `version_check` — if `True` (default), raise `cloupe_extract.UnvalidatedFormatVersionError` when the file reports a `.cloupe` internal format version outside the validated set, before extracting anything. `False` proceeds anyway (a warning is printed instead); you're then responsible for independently verifying the result.
- `um_per_px` — target tissue-image resolution in microns per pixel, the same for every data layout (Visium HD bins and cells, 55 µm spots). Default `2.0`, which keeps the reconstructed image well clear of Pillow's own decompression-bomb guard even on large capture areas; full native-resolution reconstruction can be several billion pixels and is a real crash risk. Pass `None` for full native resolution, no resize (or use `cloupe_to_spatialdata()`, which reads the native image lazily). Ignored when `include_image=False`. Before 1.0.0 this was `px_per_bin` (pixels per bin; default 4, which on 8 µm bins is the same 2 µm per pixel).
- `layout_check` — if `True` (default), raise `cloupe_extract.UnsupportedLayoutError` for layouts not handled correctly yet: several libraries in one file (spaceranger aggr), and 55 µm Visium spots on a slide type without a grid table (Visium v1, CytAssist 6.5 mm V4 and 11 mm V5 slides have one: every standard Visium slide type), whose grid indices can't be recovered. `False` reads them anyway. For 55 µm files, `read_cloupe()` records the slide type in `format_info["spot_slide"]`, and `cloupe_to_spatialdata()` represents spots as circles.

For multichannel fluorescence images, the stored image is the colour composite Space Ranger's own hires image shows, with channel names and colours in `uns['spatial'][lib]['metadata']['image_channels']`.

Returns an `anndata.AnnData` object.

### `cloupe_to_spatialdata()`

```python
cloupe_to_spatialdata(cloupe_path, library_id=None, include_image=True, version_check=True, layout_check=True)
```

Imports one `.cloupe` file into a `spatialdata.SpatialData` object, keeping the geometry plain `AnnData` can't hold. Needs `pip install "loupe2py[spatialdata]"`. Element names follow `spatialdata_io.visium_hd()`:
- `images["<lib>_full_image"]`: the full-resolution tissue image as a multiscale pyramid built from the file's own Deep Zoom levels. It is lazy: one dask chunk per tile, read from the `.cloupe` file when computed, so the file must stay readable while the image is in use.
- Cell-segmentation files: `shapes["<lib>_cell_segmentations"]` holds the exact cell polygons, coordinate-for-coordinate Space Ranger's `cell_segmentations.geojson`; `tables["cell_segmentations"]` uses instance key `cell_id`.
- Binned files: `shapes["<lib>_square_<NNN>um"]` holds exact bin outlines, the grid corners mapped through the grid-to-image homography fitted from the bin centres (residual ~5e-10 px on real data); `tables["square_<NNN>um"]` uses instance key `barcode`.

Every element is in the `"global"` coordinate system (native full-resolution pixels). The table is the `AnnData` that `cloupe_to_anndata()` builds, with obs column names sanitised for SpatialData and the originals kept in `uns["cloupe_column_names"]`.

### `read_cloupe()`

```python
read_cloupe(cloupe_path, include_image=True, version_check=True, um_per_px=2.0, include_boundaries=False, layout_check=True, verbose=True, extra_bytes_per_nonzero=0, extra_bytes_per_cell=0)
```

Lower-level: reads a `.cloupe` file entirely in memory and returns a `cloupe_extract.CloupeData`. That is a plain dataclass of numpy/scipy/Python values:
- `counts`: CSC, features × barcodes, int32;
- barcodes and features;
- full-precision positions and the scale factors;
- `image`: uint8;
- `embeddings`, plus the `in_secondary_analysis` flag;
- `clusterings` and `celltracks` as `Labels`: integer codes plus categories in file order, −1 = missing;
- `format_info`;
- with `include_boundaries=True` on a cell-segmentation file, `cell_boundaries`: the exact cell polygons as ragged arrays (`barcode_index`, `offsets`, `x`, `y`).

No `AnnData` object is built. This is what `cloupe_to_anndata()` uses, and what `Loupe2R::cloupe_to_seurat()` calls through `reticulate`. Call it directly to build a different object type. With `verbose`, it prints an up-front time and memory estimate, from the matrix's nonzero count, the barcode count, the image tiles to decode and the number of segmented cells, and then per-step timings. A warning is printed (always, `verbose` or not) when the memory estimate exceeds 75% of the machine's RAM: past that point the machine swaps and the time estimate means nothing. `extra_bytes_per_nonzero` is for front ends: the bytes per nonzero count their own conversion adds at its peak, so the estimate covers the whole import (`cloupe_to_anndata()` passes 8 for its `layers['counts']` copy), and `extra_bytes_per_cell` the same per segmented cell (Loupe2R passes 6000 when it imports polygons). The count matrix is streamed from the file straight into its final form, so `read_cloupe()` itself needs about 8 bytes per nonzero plus ~1 GB. Implemented in [`cloupe_extract`](cloupe_extract/) and re-exported here for convenience. Same `version_check` and `px_per_bin` behavior as above.

### `extract_cloupe()`

```python
extract_cloupe(cloupe_path, outdir, include_image=True, version_check=True, um_per_px=2.0)
```

`read_cloupe()` followed by writing the result as generic, SpaceRanger-convention-like files into `outdir`:
- `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`;
- `tissue_positions.csv` (full precision);
- `scalefactors_json.json`, `tissue_hires_image.png`;
- `projections.csv`;
- `clusterings.csv` and `celltracks.csv`, properly quoted, with missing values as empty fields;
- `format_info.json`.

Use it to point another tool at the files. Neither `loupe2py` nor `Loupe2R` reads these back any more; up to `loupe2py` 0.5.0 both did, through unquoted CSV and type-inferring readers. Implemented in [`cloupe_extract`](cloupe_extract/), the standalone extraction package this package depends on, and re-exported here (`from loupe2py import extract_cloupe`) for convenience — `from cloupe_extract import extract_cloupe` gets you the identical function. This is also what `Loupe2R::cloupe_to_seurat()` calls directly via `reticulate`, without going through `loupe2py` at all. Same `version_check` behavior as above; raises `UnvalidatedFormatVersionError` (also re-exported as `loupe2py.UnvalidatedFormatVersionError`) by default. Same `px_per_bin` behavior as above.

Returns `outdir`.

### CLI

```bash
python -m cloupe_extract.extract <cloupe_path> <outdir> [--no-version-check] [--um-per-px=<N>|native]
```

Command-line wrapper around `extract_cloupe()`, for use outside Python (a shell script, a pipeline step). Provided by `cloupe_extract`, not `loupe2py` itself. `--no-version-check` is the CLI equivalent of `version_check=False`. `--um-per-px=<N>` sets `um_per_px=<N>`; `--um-per-px=native` is the CLI equivalent of `um_per_px=None`. Omitting the flag uses the default (`2.0`).

## Internal

Not in `__all__`, no compatibility guarantee.

### `loupe2py.anndata_io` — underscore-prefixed, private by Python convention

Direct ports of the equivalent `Loupe2R` R helpers (`R/utils.R`) — same logic, same edge cases.

| Function | What it does |
|---|---|
| `_detect_mt_pattern(var_names)` | Returns `"MT-"` if any gene name starts with it (human convention), else `"mt-"` (mouse convention) — even if nothing matches, in which case `pct_counts_mt` ends up 0. |
| `_derive_sample_name(cloupe_path)` | Strips the directory and final extension from a `.cloupe` path to derive the default `library_id`. |
| `_categorical(labels)` | `cloupe_extract.Labels` → `pandas.Categorical` (exact labels, file-order categories, code −1 → NaN). |
| `spatialdata_io.lazy_multiscale_image(tile_reader)`, `lazy_tile_level(tile_reader, level)` | The lazy multiscale image: one dask chunk per Deep Zoom tile, read through `cloupe_extract.TileReader`. |
| `spatialdata_io.fit_grid_homography(...)`, `bin_square_shapes(data, barcodes)`, `cell_boundary_shapes(boundaries, barcodes)` | Shape construction for `cloupe_to_spatialdata()`. |
| `anndata_from_cloupe_data(data, library_id)` | Builds the `AnnData` from a `CloupeData`; `cloupe_to_anndata()` minus the file reading, so it can be tested on synthetic data. |

### `cloupe_extract.extract` — implementation detail of the dependency, not this package

The functions `read_cloupe()` actually calls (`check_format_version()`, `detect_layout()`, `image_channels()`, `stitch_image()`, `read_feature_types()`, `stitch_tiles()`, `get_spatial_projection()`, `get_cellseg_projection()`, `parse_array_position()`, `read_clustering_labels()`, `read_celltrack_labels()`, `get_embeddings()`, `read_provenance()`, ...) live in `cloupe_extract`, not `loupe2py` — see [`cloupe_extract`'s own source](cloupe_extract/src/cloupe_extract/extract.py) for the full list and behavior. Listed here only as a pointer.
