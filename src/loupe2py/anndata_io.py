"""
Assemble a squidpy-ready AnnData object from a .cloupe file.

squidpy has no object type of its own -- it operates directly on AnnData
following the convention scanpy's read_visium() established:
    adata.obsm['spatial']                         spot pixel coordinates
    adata.uns['spatial'][library_id]['images']     'hires'/'lowres' arrays
    adata.uns['spatial'][library_id]['scalefactors']
    adata.uns['spatial'][library_id]['metadata']

This module's job is exactly what R/cloupe_to_seurat.R does for Seurat:
take the CloupeData that cloupe_extract.read_cloupe() returns and assemble it
into that convention. Nothing goes through intermediate files: up to 0.5.0
this package re-read CSV/MTX text written by extract_cloupe(), which took
minutes on a large file and mangled labels (commas split columns, "01"
became 1).
"""

import os
import re
import tempfile
import warnings

import anndata as ad
import numpy as np
import pandas as pd

from cloupe_extract import read_cloupe, write_cloupe_data


def _detect_mt_pattern(var_names):
    """Return 'MT-' if any human-style mitochondrial genes are present,
    otherwise 'mt-' (mouse-style) -- matching the fallback assumed even when
    neither pattern actually matches (pct_counts_mt is then simply 0)."""
    return "MT-" if any(str(v).startswith("MT-") for v in var_names) else "mt-"


def _derive_sample_name(cloupe_path):
    """Basename with the final extension stripped (keeps internal dots,
    e.g. 'sample.v2.cloupe' -> 'sample.v2')."""
    base = os.path.basename(cloupe_path)
    return re.sub(r"\.[^.]+$", "", base)


def _row_sums(X, chunk=1 << 24):
    """Per-row sums of a CSR matrix: int64 for integer data, else float64.

    X.sum(axis=1) on int32 counts makes scipy upcast the whole data array
    to an int64 copy first -- a transient 8 bytes per nonzero, 6 GB on the
    11 mm Visium HD sample -- and so does np.add.reduceat(..., dtype=).
    Here the cast happens one block of rows (~`chunk` entries) at a time.
    """
    dtype = np.int64 if np.issubdtype(X.dtype, np.integer) else np.float64
    n = X.shape[0]
    out = np.zeros(n, dtype=dtype)
    indptr = X.indptr
    r = 0
    while r < n:
        r_end = int(np.searchsorted(indptr, indptr[r] + chunk, side="right")) - 1
        r_end = min(max(r_end, r + 1), n)
        lo, hi = int(indptr[r]), int(indptr[r_end])
        nonempty = np.flatnonzero(np.diff(indptr[r:r_end + 1]))
        if len(nonempty):
            # Segment j runs from row nonempty[j]'s start to the next
            # nonempty row's start: exactly that row's entries.
            seg = X.data[lo:hi].astype(dtype)
            out[r + nonempty] = np.add.reduceat(seg, indptr[r:r_end][nonempty] - lo)
        r = r_end
    return out


def _categorical(labels):
    """cloupe_extract Labels -> pandas Categorical: exact label strings,
    categories in the file's own order, code -1 -> NaN."""
    return pd.Categorical.from_codes(labels.codes, categories=labels.categories)


def anndata_from_cloupe_data(data, library_id):
    """Build the AnnData object from a cloupe_extract CloupeData.

    Split out of cloupe_to_anndata() so it can be tested on synthetic
    CloupeData without a real .cloupe file.
    """
    # ---- Count matrix: CSC features x barcodes; .T is CSR barcodes x features ----
    X = data.counts.T.tocsr()
    # Gene names made unique the way var_names_make_unique() does, but
    # before the object exists, so AnnData doesn't warn about duplicates.
    var = pd.DataFrame(
        {"gene_ids": data.feature_ids, "feature_types": data.feature_types},
        index=ad.utils.make_index_unique(pd.Index([str(n) for n in data.feature_names], name=None)),
    )
    obs = pd.DataFrame(index=pd.Index(data.barcodes, name=None))
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()

    # ---- Sample identity ----
    adata.obs["library_id"] = library_id

    # ---- percent-mito / basic QC (no scanpy dependency) ----
    # Column names deliberately match sc.pp.calculate_qc_metrics()'s own
    # output names, so results stay consistent if the user re-runs it.
    mt_mask = adata.var_names.str.startswith(_detect_mt_pattern(adata.var_names))
    total_counts = _row_sums(adata.X)
    mt_counts = _row_sums(adata.X[:, mt_mask].tocsr())
    adata.obs["total_counts"] = total_counts
    adata.obs["n_genes_by_counts"] = adata.X.getnnz(axis=1)
    adata.obs["pct_counts_mt"] = np.divide(
        mt_counts, total_counts,
        out=np.zeros_like(mt_counts, dtype=float), where=total_counts > 0,
    ) * 100

    # ---- Spatial coordinates (full float64 precision) ----
    adata.obs["in_tissue"] = 1
    adata.obs["array_row"] = data.array_row
    adata.obs["array_col"] = data.array_col
    if data.has_spatial:
        adata.obsm["spatial"] = np.column_stack([data.pxl_col, data.pxl_row])

    # ---- uns['spatial'][library_id]: images / scalefactors / metadata ----
    images = {}
    if data.image is not None:
        # float32 in [0,1], NOT uint8 [0,255] -- matplotlib.image.imread()
        # (what scanpy/squidpy use to load these PNGs) returns float32
        # [0,1]; uint8 here would render spatial plots ~255x too bright.
        arr = data.image.astype(np.float32) / 255.0
        # Only one raster is ever stored; register it under both keys so
        # nothing defaulting to img_key="lowres" hits a KeyError. The scale
        # factors under both keys describe that same raster.
        images["hires"] = arr
        images["lowres"] = arr
    metadata = {}
    channels = data.format_info.get("image_channels") or []
    if len(channels) > 1:
        # Multichannel fluorescence: the stored image is the colour
        # composite; record which channel got which colour.
        metadata["image_channels"] = [dict(c) for c in channels]
    adata.uns["spatial"] = {library_id: {
        "images": images,
        "scalefactors": dict(data.scalefactors),
        "metadata": metadata,
    }}

    # ---- Format versions / provenance / bin size -> uns ----
    fmt_info = data.format_info
    if fmt_info.get("warnings"):
        warnings.warn(
            "Unvalidated .cloupe format version(s) detected:\n  "
            + "\n  ".join(fmt_info["warnings"])
            + "\nExtraction proceeded, but treat results with extra scrutiny."
        )
    adata.uns["cloupe_format_info"] = fmt_info["versions"]
    # What the file records about its own origin (sample name, pipeline,
    # image source). Space Ranger's version is NOT recorded in .cloupe
    # files, so pipeline_version is normally absent.
    adata.uns["cloupe_provenance"] = {
        k: v for k, v in (fmt_info.get("provenance") or {}).items() if v is not None
    }
    if data.scalefactors.get("bin_size_um") is not None:
        adata.uns["bin_size_um"] = data.scalefactors["bin_size_um"]
    # 55 um Visium: which slide type's barcode -> grid table gave array_row/col.
    if fmt_info.get("spot_slide"):
        adata.uns["cloupe_spot_slide"] = dict(fmt_info["spot_slide"])

    # ---- Non-spatial embeddings (UMAP, ...) -> obsm['X_<name>'] ----
    for name, coords in data.embeddings.items():
        adata.obsm[f"X_{name.lower()}"] = coords
    if data.embeddings:
        print(f"Added reductions: {', '.join(n.lower() for n in data.embeddings)}")
        # Barcodes Space Ranger excluded from secondary analysis have NaN
        # embeddings and no cluster label (they are absent from its own
        # analysis/ outputs); flag them rather than drop them, since their
        # counts and positions are still real.
        adata.obs["sr_in_secondary_analysis"] = data.in_secondary_analysis
        n_excl = int((~data.in_secondary_analysis).sum())
        if n_excl:
            print(f"{n_excl:,} barcode(s) were excluded from Space Ranger's secondary "
                  "analysis: NaN embeddings, no cluster label "
                  "(see obs['sr_in_secondary_analysis'])")

    # ---- Space Ranger clusterings -> obs['sr_<name>'] (categorical) ----
    for name, labels in data.clusterings.items():
        adata.obs[f"sr_{name}"] = _categorical(labels)
    if data.clusterings:
        print(f"Added {len(data.clusterings)} Space Ranger clustering(s) (prefix 'sr_')")

    # ---- User cell tracks (Loupe Browser annotations) -> obs ----
    for name, labels in data.celltracks.items():
        if name in adata.obs.columns:
            warnings.warn(f"Cell track '{name}' overwrites an existing obs column")
        adata.obs[name] = _categorical(labels)
    if data.celltracks:
        print(f"Added {len(data.celltracks)} user cell track(s)")

    return adata


def cloupe_to_anndata(
    cloupe_path,
    library_id=None,
    include_image=True,
    outdir=None,
    keep_files=False,
    version_check=True,
    px_per_bin=4.0,
    layout_check=True,
):
    """Import a 10x Genomics .cloupe file into a squidpy-ready AnnData object.

    Reads the file with cloupe_extract.read_cloupe(), entirely in memory,
    then assembles an AnnData object with the count matrix, spatial
    coordinates, tissue image, UMAP embedding, Space Ranger cluster labels
    and any Loupe Browser cell-track annotations -- following the same
    obsm['spatial']/uns['spatial'] convention scanpy's read_visium() (and
    squidpy.read.visium()) use.

    Parameters
    ----------
    cloupe_path : str
        Path to the .cloupe file.
    library_id : str, optional
        Identifier for this sample. Becomes the uns['spatial'] dict key and
        obs['library_id']. Defaults to the .cloupe filename (extension
        stripped).
    include_image : bool
        Whether to extract and embed the tissue image. Requires Pillow.
    outdir : str, optional
        If given, also write the extracted data there as Space
        Ranger-convention files (see cloupe_extract.write_cloupe_data()).
        Not needed to build the object; useful for interchange or debugging.
    keep_files : bool
        If True and outdir is None, write those files to a new temporary
        directory and keep it (its path is printed).
    version_check : bool
        If True (default), raise cloupe_extract.UnvalidatedFormatVersionError
        when the file's internal .cloupe format version(s) haven't been
        validated against real paired SpaceRanger output. Pass False to
        proceed anyway (a warning is still printed and recorded in
        uns['cloupe_format_info']) -- you are then responsible for
        independently verifying the result before trusting it.
    px_per_bin : float or None
        Target tissue-image resolution, as output pixels per finest-grid
        bin (or per nominal 10um cell for cell-segmentation-mode files).
        Default 4.0 keeps the reconstructed image well clear of Pillow's
        own decompression-bomb guard even on large capture areas -- full
        native-resolution reconstruction can be multiple billion pixels and
        is a real crash risk, reproduced directly against a real large
        sample. Pass None for full native resolution, no resize. Ignored
        when include_image=False. See cloupe_extract.extract_cloupe()'s own
        docstring for the full reasoning.
    layout_check : bool
        If True (default), raise cloupe_extract.UnsupportedLayoutError for
        data layouts not handled correctly yet: several libraries in one
        file (spaceranger aggr), and standard 55 um Visium spots on a slide
        type without a grid table (array_row/array_col can't be recovered;
        Visium v1 and CytAssist 6.5 mm and 11 mm slides are supported). False reads
        them anyway, at your own risk; the error message says what is wrong.

    Returns
    -------
    anndata.AnnData
        With obs columns library_id, total_counts, n_genes_by_counts,
        pct_counts_mt, in_tissue, array_row, array_col, plus any Space
        Ranger clusterings (prefixed sr_, categorical, categories in the
        file's order), sr_in_secondary_analysis, and user cell tracks
        (categorical, labels exactly as stored); obsm 'spatial' and any
        embeddings (X_umap, etc.); uns['spatial'], uns['cloupe_format_info'],
        uns['cloupe_provenance'], uns['bin_size_um']. Barcodes Space Ranger
        excluded from secondary analysis keep their counts and positions
        but have NaN embeddings and missing (NaN) cluster labels, matching
        Space Ranger's own analysis/ outputs, which omit them.
    """
    cloupe_path = os.path.abspath(os.path.expanduser(cloupe_path))
    if not os.path.exists(cloupe_path):
        raise FileNotFoundError(cloupe_path)

    data = read_cloupe(
        cloupe_path, include_image=include_image, version_check=version_check,
        px_per_bin=px_per_bin, layout_check=layout_check,
        extra_bytes_per_nonzero=8,  # the layers["counts"] copy
    )
    if outdir is None and keep_files:
        outdir = tempfile.mkdtemp(prefix="cloupe_")
    if outdir is not None:
        write_cloupe_data(data, outdir)
        print(f"Wrote extracted files to {outdir}")

    print("Building AnnData object...")
    lib = library_id or _derive_sample_name(cloupe_path)
    if include_image and data.image is None:
        warnings.warn("No tissue image found in this .cloupe file "
                      "(or Pillow is not installed: pip install Pillow)")
    adata = anndata_from_cloupe_data(data, lib)
    print(
        f"Done!  {adata.n_obs} spots x {adata.n_vars} genes  |  "
        f"library_id: {lib}  |  image: {'yes' if data.image is not None else 'none'}"
    )
    return adata
