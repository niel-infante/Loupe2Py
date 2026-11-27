"""
Extract data from 10x Genomics .cloupe files into a set of generic,
SpaceRanger-convention-like intermediate files.

Usage (library):
    from cloupe_extract.extract import extract_cloupe
    extract_cloupe("sample.cloupe", "/path/to/outdir")

    # If the file reports an unvalidated internal format version, the call
    # above raises UnvalidatedFormatVersionError instead of guessing. Opt in
    # to the old warn-and-proceed behavior explicitly:
    extract_cloupe("sample.cloupe", "/path/to/outdir", version_check=False)

    # The tissue image (if include_image=True, the default) is reconstructed
    # at ~4 output pixels per bin by default, not native resolution -- large
    # capture areas can be multi-billion-pixel at native, a real crash risk
    # both here and for downstream consumers. Pass px_per_bin=None for the
    # old, only behavior (full native resolution); px_per_bin=<a different
    # number> for a different fast/small vs. higher-fidelity tradeoff.
    extract_cloupe("sample.cloupe", "/path/to/outdir", px_per_bin=None)

Usage (CLI):
    python -m cloupe_extract.extract <cloupe_path> <outdir> [--no-version-check] [--px-per-bin=<N>|native]

Outputs written to outdir:
    matrix.mtx.gz           - sparse count matrix (Market Exchange format)
    barcodes.tsv.gz          - barcode list (one per line)
    features.tsv.gz          - feature table (id, name, type)
    tissue_positions.csv     - spatial coordinates
    scalefactors_json.json   - scale factors for image alignment
    tissue_hires_image.png   - stitched tissue image (if tiles present)
    projections.csv          - UMAP and other embeddings (NA for barcodes
                                Space Ranger excluded from secondary analysis)
    clusterings.csv          - Spaceranger graph and k-means cluster labels
                                (NA for the same excluded barcodes)
    celltracks.csv           - user-created annotations (if any)
    format_info.json         - detected .cloupe format versions + any
                                unvalidated-version warnings (written even
                                when version_check=True raises, so the
                                detected versions are still on record), plus
                                "provenance": what the file records about its
                                own origin (see read_provenance())

Requires: scipy, numpy, Pillow. The .cloupe binary parser (cellgeni/cloupe)
is vendored in cloupe_extract._vendor.cloupe -- no external install or path
configuration needed.

This module is deliberately framework-agnostic: it has no knowledge of
Seurat, AnnData, or any other downstream object model. loupe2py (Python,
AnnData) and Loupe2R (R, Seurat, via reticulate) both depend on this
package and build on top of it by reading the files it writes.
"""

import gzip
import io
import json
import os
import re
import struct
import sys

import numpy as np
import scipy.io
import scipy.sparse

try:
    from PIL import Image
    _HAS_PILLOW = True
except ImportError:
    _HAS_PILLOW = False

from ._vendor.cloupe import Cloupe


# ---------------------------------------------------------------------------
# Format version guard
# ---------------------------------------------------------------------------

# Known-good format versions, seeded from real Visium HD .cloupe files in
# both binned and cell-segmentation modes (multiple samples/labs; same
# values validated for Loupe2R). Grow these sets as new files are
# validated; an unrecognized version raises UnvalidatedFormatVersionError
# by default, since the parser may well still be correct -- it just hasn't
# been checked -- but callers must opt in (extract_cloupe(..., version_check=False))
# to accept that risk rather than having it silently absorbed as a warning.
#
# These are .cloupe INTERNAL format versions, not SpaceRanger pipeline
# versions, and the two do not move together: SpaceRanger 4.1.0 emits the
# exact same combination as 4.0.1 (container 9.0.0 / run 3.0.0 / matrix
# 6.3.0 / projection 4.1.0), verified directly on a real 4.1.0 run. So this
# guard cannot tell a new SpaceRanger release from an already-validated one
# whenever the internal format is unchanged -- a 4.1.0 file sails through
# untouched. That is not a reason to loosen the guard (it still catches a
# genuine format bump), but it does mean passing the guard is NOT evidence
# that a given SpaceRanger version was ever validated; only real paired-
# output concordance is. SpaceRanger versions actually validated so far:
# 3.0.0, 4.0.1, 4.1.0 (see each package's CLAUDE.md for what was checked).
_TESTED_VERSIONS = {
    "container": {"9.0.0", "8.0.0"},
    "run": {"3.0.0"},
    "matrix": {"6.3.0", "6.2.0"},
    "projection": {"4.1.0"},
}


class UnvalidatedFormatVersionError(RuntimeError):
    """Raised when a .cloupe file reports internal format version(s) outside
    _TESTED_VERSIONS and extract_cloupe() was not called with version_check=False.

    The parser may well still handle the file correctly -- this format
    version combination just hasn't been checked against real paired
    SpaceRanger output. Catch this specifically, or pass version_check=False,
    to proceed anyway.
    """


def check_format_version(cloupe_obj):
    """Compare this file's internal format versions against the known-tested set.

    Returns a dict with 'versions' (what was found) and 'warnings' (a list of
    human-readable strings for anything outside _TESTED_VERSIONS).
    """
    runs = cloupe_obj.index_block.get("Runs", [])
    matrices = cloupe_obj.index_block.get("Matrices", [])
    projections = cloupe_obj.index_block.get("Projections", [])

    versions = {
        "container": cloupe_obj.header.get("version"),
        "run": runs[0].get("FormatVersion") if runs else None,
        "matrix": matrices[0].get("FormatVersion") if matrices else None,
        "projection": sorted({
            p.get("FormatVersion") for p in projections if p.get("FormatVersion")
        }),
    }

    warnings = []
    for key in ("container", "run", "matrix"):
        v = versions.get(key)
        if v is not None and v not in _TESTED_VERSIONS[key]:
            warnings.append(
                f"{key} format version '{v}' has not been validated "
                f"(tested: {sorted(_TESTED_VERSIONS[key])})"
            )
    for v in versions.get("projection", []):
        if v not in _TESTED_VERSIONS["projection"]:
            warnings.append(
                f"projection format version '{v}' has not been validated "
                f"(tested: {sorted(_TESTED_VERSIONS['projection'])})"
            )

    return {"versions": versions, "warnings": warnings}


# ---------------------------------------------------------------------------
# Image reconstruction
# ---------------------------------------------------------------------------

def target_image_size(img_dims, spot_diam, px_per_bin):
    """Compute the (width, height) stitch_tiles() should target for a given
    px_per_bin request, or None for native resolution (no resize).

    spot_diam is the caller's already-computed effective bin size in native
    pixels (bin_px for binned-mode files, a nominal 10um-equivalent for
    cell-segmentation-mode files, or 1.0 as a last-resort fallback -- see
    extract_cloupe()). px_per_bin is a continuous scale factor (how many
    output pixels should span one bin), not a literal per-bin pixel grid --
    native bin size is itself non-integer in pixels, and the result is one
    uniform resize applied to the whole image, not a re-tiling snapped to
    bin boundaries.

    The max(1.0, ...) clamp below is load-bearing: without it, a
    px_per_bin finer than the file's actual bin resolution would request an
    UPSAMPLED, larger-than-native canvas, defeating the entire point of this
    parameter. It's also what makes this a no-op (native resolution) for any
    file whose native resolution is already coarser than the requested
    px_per_bin -- e.g. a sample with spot_diam=1.72 under the default
    px_per_bin=4 clamps straight back to native, not an upsampled 1.72/4 of
    it.
    """
    if not img_dims or px_per_bin is None:
        return None
    downsample_factor = max(1.0, spot_diam / px_per_bin)
    return (
        max(1, round(img_dims[0] / downsample_factor)),
        max(1, round(img_dims[1] / downsample_factor)),
    )


def _select_pyramid_level(img_w, img_h, levels, target_level=None, target_size=None):
    """Pure logic: which pyramid level a request would source from, and the
    final resize target -- factored out of stitch_tiles() so the same
    selection can be predicted (for memory estimation, see
    estimate_image_memory()) without touching any tile pixel data. Keeping
    this as the one place this logic lives also avoids stitch_tiles() and
    estimate_image_memory() silently drifting apart if it's ever changed.

    Returns (src_level, level_w, level_h, resize_to) -- level_w/level_h are
    the actual canvas dimensions stitch_tiles() would allocate; resize_to is
    None (no further resize) or the final (width, height) target.
    """
    max_level = max(levels)

    def level_downsample(level):
        # Ratio of native resolution to this level's own resolution;
        # level_downsample(max_level) == 1 (native).
        return 2 ** (max_level - level)

    resize_to = target_size
    if target_level is not None:
        src_level = target_level
    elif target_size is None:
        src_level = max_level
    else:
        tw, th = target_size
        # Never upsample on this automatic path -- clamp to at least native.
        req_downsample = max(1.0, min(img_w / tw, img_h / th))
        eligible = [lvl for lvl in levels if level_downsample(lvl) <= req_downsample]
        # eligible always contains max_level (its downsample is 1 <= req_downsample>=1).
        src_level = max(eligible, key=level_downsample)  # coarsest level still >= target res
        # Clamp the FINAL resize too, independently per axis -- level
        # selection above only avoided upsampling the tile SOURCE; a
        # target_size larger than native on one or both axes would still
        # upsample at the resize step below without this. Only clamps when
        # actually needed (tw/th already <= native passes through
        # unchanged, so a non-square target_size still hits exactly).
        resize_to = (min(round(tw), img_w), min(round(th), img_h))

    d = level_downsample(src_level)
    level_w = -(-img_w // d)  # ceil division
    level_h = -(-img_h // d)
    return src_level, level_w, level_h, resize_to


def _tile_layout(tile_size, tile_overlap, col, row):
    """Where one Deep Zoom tile's own content sits, within its level.

    The .cloupe tile pyramid uses the Deep Zoom (DZI) convention: each tile
    stores TileSize x TileSize pixels of its own content plus TileOverlap
    pixels duplicated from each neighbor that exists. So tile (0, 0) is
    (TileSize + overlap) wide, interior tiles are (TileSize + 2*overlap),
    and the edge tiles are shorter. A tile's own content starts at
    (col * TileSize, row * TileSize) in level pixel coordinates, at local
    offset (overlap if col > 0 else 0, overlap if row > 0 else 0) inside the
    tile image. Confirmed on a real Visium HD file (TileSize=512,
    TileOverlap=1): tile 0_0 is 513x513, interior tiles 514x514, and column 0
    of tile (c+1, r) is pixel-identical to column 512 of tile (c, r).

    Returns (x0, y0, lead_x, lead_y): the level-space origin of the tile's
    own content, and how many leading overlap pixels to skip in the tile.
    """
    lead_x = tile_overlap if col > 0 else 0
    lead_y = tile_overlap if row > 0 else 0
    return col * tile_size, row * tile_size, lead_x, lead_y


def _normalize_region(region, img_w, img_h):
    """Clip a native-pixel (x0, y0, x1, y1) region to the image; None means
    the whole image. Raises ValueError for a region with no overlap."""
    if region is None:
        return 0, 0, img_w, img_h
    x0, y0, x1, y1 = (int(round(v)) for v in region)
    x0, y0 = max(0, x0), max(0, y0)
    x1, y1 = min(img_w, x1), min(img_h, y1)
    if x1 <= x0 or y1 <= y0:
        raise ValueError(
            f"region {tuple(region)} does not overlap the {img_w}x{img_h} image"
        )
    return x0, y0, x1, y1


def stitch_tiles(cloupe_obj, target_level=None, target_size=None, region=None):
    """Reconstruct a tissue image from the cloupe tile pyramid.

    Parameters
    ----------
    target_level : int, optional
        Explicit source pyramid level to stitch from. None (default) means
        "pick the level automatically": the highest (native) level if
        target_size is also None, otherwise the coarsest level whose own
        resolution is still >= target_size (so tiles are never upsampled on
        this automatic path -- only downsampled, once, via the final resize
        below). Passing target_level explicitly alongside target_size is a
        fully deliberate call and may upsample.
    target_size : (width, height), optional
        Desired output pixel dimensions (of the region, if one is given).
        None (default) means no resize -- the output is exactly the selected
        level's own resolution (for the default target_level=None this is
        the full native image, unchanged).
    region : (x0, y0, x1, y1), optional
        Only reconstruct this rectangle, given in NATIVE full-resolution
        pixel coordinates (the same frame as pxl_col/pxl_row), clipped to
        the image. Only the tiles intersecting it are decoded, so a small
        region of a multi-billion-pixel image is cheap. None (default) means
        the whole image. At a coarser source level the region's edges are
        rounded outward to that level's pixel grid.

    Returns
    -------
    PIL.Image, or None if no tiles are present or Pillow is missing.

    Tile placement follows the Deep Zoom layout -- see _tile_layout(). Up to
    cloupe_extract 0.4.0 tiles were instead placed (TileSize - TileOverlap)
    apart, i.e. every 511 px for 512 px tiles with a 1 px overlap. That
    shifted each tile one pixel up and left of the one before it, an error
    that accumulated across the image (~79-127 px, 22-35 um, across the
    capture area of the public CRC sample) and left the last columns and
    rows blank. Reported by a JBT reviewer; fixed after 0.4.0.

    Two older bugs were fixed by the level-sizing mechanism below.
    (1) Any explicit target_level other than the default always allocated a
    canvas at the tile set's full NATIVE Dims, then pasted that level's
    (spatially coarser, so fewer and smaller-footprint) tiles using the
    native level's stride -- producing a mostly-blank canvas with a small,
    wrongly-placed patch near the origin, not a genuine downsampled
    reconstruction. (2) The default (native-resolution, always) had no way
    to produce anything smaller, which is a real crash risk for large
    capture areas: Pillow's own decompression-bomb guard on reload, and (via
    Loupe2R's png::readPNG()) R's double-precision expansion of the pixel
    array, have both been reproduced crashing outright on a real ~3.67
    billion pixel sample. The fix for both: size the canvas to the
    *selected level's own* resolution (each level's tiles are already
    correctly numbered within that level's own downsampled grid, using the
    same Deep Zoom TileSize/overlap layout at every level), then apply one
    final resize to the actual requested target_size if given.
    """
    if not _HAS_PILLOW:
        print("[cloupe] Pillow not installed - skipping image extraction "
              "(pip install Pillow to enable)", flush=True)
        return None

    tile_sets = cloupe_obj.index_block.get("SpatialImageTiles", [])
    if not tile_sets:
        return None

    ts = tile_sets[0]
    tiles = ts.get("Tiles", {})
    if not tiles:
        return None

    img_w, img_h = ts["Dims"]
    tile_size = ts["TileSize"]
    tile_overlap = ts.get("TileOverlap", 0)

    # Region in native pixels (the whole image by default). Level selection
    # is driven by the region's own size, so for region=None this is exactly
    # the whole-image selection estimate_image_memory() also predicts.
    rx0, ry0, rx1, ry1 = _normalize_region(region, img_w, img_h)
    levels = sorted({int(k.split("/")[0]) for k in tiles})
    src_level, _, _, resize_to = _select_pyramid_level(
        rx1 - rx0, ry1 - ry0, levels,
        target_level=target_level, target_size=target_size,
    )

    # The same region in the source level's own pixel grid, rounded outward.
    d = 2 ** (max(levels) - src_level)
    full_lw, full_lh = -(-img_w // d), -(-img_h // d)  # ceil division
    lx0, ly0 = rx0 // d, ry0 // d
    lx1, ly1 = min(full_lw, -(-rx1 // d)), min(full_lh, -(-ry1 // d))
    level_w, level_h = lx1 - lx0, ly1 - ly0

    # Only the tiles intersecting the region, in a deterministic order.
    tile_keys = []
    for row in range(ly0 // tile_size, (ly1 - 1) // tile_size + 1):
        for col in range(lx0 // tile_size, (lx1 - 1) // tile_size + 1):
            key = f"{src_level}/{col}_{row}.png"
            if key in tiles:
                tile_keys.append((key, col, row))
    if not tile_keys:
        return None

    canvas = None
    for key, col, row in tile_keys:
        info = tiles[key]
        tile_img = Image.open(io.BytesIO(
            cloupe_obj.read_block(info["Start"], info["End"])
        ))
        if canvas is None:
            # Mode comes from the source tiles (could be "P" or "L"); it is
            # normalized to RGB after stitching, below.
            canvas = Image.new(tile_img.mode, (level_w, level_h))

        # This tile's own content (overlap stripped) spans level pixels
        # [x0, x0 + tile_size) x [y0, y0 + tile_size), clipped to the level.
        x0, y0, lead_x, lead_y = _tile_layout(tile_size, tile_overlap, col, row)
        cx0, cy0 = max(x0, lx0), max(y0, ly0)
        cx1 = min(x0 + tile_size, lx1, x0 + tile_img.width - lead_x)
        cy1 = min(y0 + tile_size, ly1, y0 + tile_img.height - lead_y)
        if cx1 <= cx0 or cy1 <= cy0:
            continue
        piece = tile_img.crop((
            cx0 - x0 + lead_x, cy0 - y0 + lead_y,
            cx1 - x0 + lead_x, cy1 - y0 + lead_y,
        ))
        canvas.paste(piece, (cx0 - lx0, cy0 - ly0))

    # Force a standard 3-channel RGB image so downstream consumers always get
    # a consistent array shape regardless of the source tile mode.
    canvas = canvas.convert("RGB")

    if resize_to is not None and (level_w, level_h) != tuple(resize_to):
        canvas = canvas.resize(
            (max(1, round(resize_to[0])), max(1, round(resize_to[1]))),
            Image.LANCZOS,
        )

    return canvas


def estimate_image_memory(cloupe_path, px_per_bin=(None, 16.0, 8.0, 4.0, 2.0, 1.0),
                           version_check=True):
    """Scope tissue-image memory cost across candidate px_per_bin values,
    without doing a real extraction.

    Opens the file with load_csr=False, which skips the only genuinely
    large arrays in a .cloupe file (CSRValues/CSRPointers/CSRIndices --
    the count matrix itself, which can be billions of entries). Barcodes,
    features, UMICounts, and Projections are still read (all O(n_barcodes)
    or O(n_features), a few MB even at ~500K barcodes), and no tile pixel
    data is ever decoded -- SpatialImageTiles' level/tile index is plain
    metadata already sitting in index_block. This is why this function is
    cheap enough to call just to scope the problem, unlike extract_cloupe()
    itself.

    Two memory numbers are reported per resolution, from two different,
    separately crash-prone code paths (see stitch_tiles() and NEWS.md for
    the real crashes these approximate):

    - python_peak_gb: stitch_tiles()'s own peak (Pillow/numpy side). Modeled
      as the selected pyramid level's canvas at 3 bytes/pixel (RGB, uint8),
      doubled as a deliberately rough allowance for the transient overlap
      during .convert("RGB") and the final .resize() (both briefly hold two
      full-size copies at once). This is an approximation, not a profiled
      measurement.
    - r_reload_peak_gb: the tighter constraint in practice, downstream in
      Loupe2R -- png::readPNG() expands every pixel channel to an R double
      (8 bytes), so this is (final width x height x 3 channels x 8 bytes).

    Parameters
    ----------
    cloupe_path : str
    px_per_bin : iterable of (float or None)
        Candidate resolutions to report on, in the same units as
        extract_cloupe()'s px_per_bin. None means native (no resize).
    version_check : bool
        Same meaning as extract_cloupe()'s. Still enforced here: img_dims
        and spot_diam come from the same sections a bad format-version
        guess could get wrong just as easily as the heavier extraction path.

    Returns
    -------
    list of dict, one per requested px_per_bin (input order preserved), each
    with keys: px_per_bin, image_size (width, height tuple), clamped_to_native
    (bool -- True if this candidate's request was coarser than what native
    resolution already provides, so no downsampling actually happens),
    python_peak_gb, r_reload_peak_gb.

    Raises
    ------
    UnvalidatedFormatVersionError
        If version_check is True (default) and the file reports a format
        version combination outside _TESTED_VERSIONS.
    ValueError
        If the file has no tissue image tiles to estimate.
    """
    cl = Cloupe(cloupe_path, load_csr=False)

    fmt_info = check_format_version(cl)
    if fmt_info["warnings"] and version_check:
        raise UnvalidatedFormatVersionError(
            f"{os.path.basename(cloupe_path)} reports .cloupe format version(s) "
            "that have not been validated against real paired SpaceRanger "
            "output:\n" + "\n".join(f"  - {w}" for w in fmt_info["warnings"]) +
            "\nThe parser may still be correct -- it just hasn't been checked "
            "for this specific version combination. Pass version_check=False "
            "to proceed anyway; you are then responsible for independently "
            "verifying the result before trusting it."
        )

    img_dims = None
    tiles = {}
    for ts in cl.index_block.get("SpatialImageTiles", []):
        img_dims = ts.get("Dims")
        tiles = ts.get("Tiles", {})
        break
    if not img_dims or not tiles:
        raise ValueError(
            f"{os.path.basename(cloupe_path)} has no tissue image tiles to estimate."
        )

    img_w, img_h = img_dims
    levels = sorted({int(k.split("/")[0]) for k in tiles})
    spot_diam = _spot_diam_from_spatial(get_spatial_projection(cl))

    results = []
    for ppb in px_per_bin:
        target_size = target_image_size(img_dims, spot_diam, ppb)
        if target_size is None:
            level_w, level_h = img_w, img_h
            final_w, final_h = img_w, img_h
        else:
            _, level_w, level_h, resize_to = _select_pyramid_level(
                img_w, img_h, levels, target_size=target_size
            )
            final_w, final_h = resize_to

        canvas_px = level_w * level_h
        python_peak_gb = 2 * canvas_px * 3 / 1e9
        r_reload_peak_gb = final_w * final_h * 3 * 8 / 1e9

        results.append({
            "px_per_bin": ppb,
            "image_size": (final_w, final_h),
            "clamped_to_native": ppb is not None and (final_w, final_h) == (img_w, img_h),
            "python_peak_gb": python_peak_gb,
            "r_reload_peak_gb": r_reload_peak_gb,
        })

    return results


# ---------------------------------------------------------------------------
# Spatial coordinates
# ---------------------------------------------------------------------------

def _polygon_centroid(ring):
    """True area centroid of a simple polygon ring via the shoelace formula.

    ring: sequence of [x, y] pairs (GeoJSON exterior ring; closed or not --
    both work, since a redundant closing vertex contributes a zero-length
    edge). Falls back to a plain vertex average for degenerate (zero-area)
    rings, e.g. a 1-2 point sliver.
    """
    pts = np.asarray(ring, dtype=np.float64)
    x, y = pts[:, 0], pts[:, 1]
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    cross = x * y2 - x2 * y
    area2 = cross.sum()
    if abs(area2) < 1e-9:
        return float(x.mean()), float(y.mean())
    cx = ((x + x2) * cross).sum() / (3 * area2)
    cy = ((y + y2) * cross).sum() / (3 * area2)
    return float(cx), float(cy)


def _cellseg_positions_from_geojson(cloupe_obj, geojson_field, barcodes, n_barcodes):
    """Per-cell true area centroids from CellSegs' embedded GeoJSON boundaries.

    This is the exact, complete cell-boundary data SpaceRanger's own official
    pipeline uses -- confirmed byte-identical (coordinate-for-coordinate) to
    real paired segmented_outputs/cell_segmentations.geojson on a real Visium
    HD sample. Distinct from the coarser Centers/Sizes rect decomposition
    below: rects are a compact, lossy tiling of each cell's mask (~2.1M rects
    for ~148k cells in that sample) that only covers ~69% of the 2 um bins
    SpaceRanger itself assigns to a cell; a naive rect-center average is
    biased by that missing coverage. The polygon boundary has no such gap.

    Returns (pxl_col, pxl_row, found) as float arrays of length n_barcodes;
    found[i] is False where barcode i has no matching polygon (caller should
    fall back to the rect-based estimate for those).
    """
    raw = cloupe_obj.read_block(geojson_field["Start"], geojson_field["End"])
    gj = json.loads(raw)

    # Map each barcode's own encoded cell id -> its index, parsed from the
    # barcode string itself rather than reconstructed, so this doesn't
    # depend on assuming a fixed zero-pad width or "-1" suffix.
    cellid_to_idx = {}
    for i, bc in enumerate(barcodes):
        m = re.match(r"^cellid_(\d+)-\d+$", bc)
        if m:
            cellid_to_idx[int(m.group(1))] = i

    pxl_col = np.full(n_barcodes, np.nan)
    pxl_row = np.full(n_barcodes, np.nan)
    found = np.zeros(n_barcodes, dtype=bool)

    for feat in gj.get("features", []):
        if feat.get("geometry", {}).get("type") != "Polygon":
            continue
        idx = cellid_to_idx.get(feat.get("properties", {}).get("cell_id"))
        if idx is None:
            continue
        cx, cy = _polygon_centroid(feat["geometry"]["coordinates"][0])
        pxl_col[idx] = cx
        pxl_row[idx] = cy
        found[idx] = True

    return pxl_col, pxl_row, found


def _cellseg_positions_from_rects(cloupe_obj, cs, n_barcodes):
    """Per-cell position as the unweighted average of CellSegs rect centers.

    Coarser fallback for files/barcodes without GeoJSON coverage -- see
    get_cellseg_projection()'s docstring for why GeoJSON is preferred.

    Returns (pxl_col, pxl_row, found) as float arrays of length n_barcodes.
    """
    n_rects = cs["RectCount"]

    raw_c = cloupe_obj.read_block(cs["Centers"]["Start"], cs["Centers"]["End"])
    # Struct-of-arrays layout: [x0, x1, ..., xN-1, y0, y1, ..., yN-1], NOT
    # interleaved (x0, y0, x1, y1, ...). This matches the same convention the
    # Cloupe class's own Projections parser already uses elsewhere in this
    # file format (see how "coordinates" is built in the vendored cloupe.py:
    # each axis's full run of values comes first, then the next axis's).
    # An earlier version of this function used .reshape(n_cells, 2), which
    # silently paired up two nearby same-axis values as a fake (x, y) pair
    # for a large fraction of segments -- producing near-perfect
    # pxl_row=pxl_col diagonal artifacts for ~30-40% of cells in every real
    # cell-segmented .cloupe file checked. Confirmed by an independent
    # signal too: per-segment corr(x, y) is ~0.99 under the wrong reshape
    # (implausible for real 2D tissue positions) and drops to a normal,
    # weak ~-0.15 under this one.
    centers = np.frombuffer(raw_c, dtype=np.float64).reshape(2, n_rects).T
    # The CellSegs "Sizes" field (per-rect width/height) shares this same
    # struct-of-arrays layout; used by the GeoJSON path above, not here.

    raw_bi = cloupe_obj.read_block(
        cs["BarcodeIndices"]["Start"], cs["BarcodeIndices"]["End"]
    )
    bi = np.frombuffer(raw_bi, dtype=np.int32)

    # -1 (or other negative values) marks an unassigned cell segment in 10x's
    # index-array convention; np.bincount() raises on negative input, so drop
    # those segments before centroid-averaging.
    assigned = bi >= 0
    bi, centers = bi[assigned], centers[assigned]

    counts = np.bincount(bi, minlength=n_barcodes)
    safe_cnt = np.maximum(counts, 1)
    pxl_col = np.bincount(bi, weights=centers[:, 0], minlength=n_barcodes) / safe_cnt
    pxl_row = np.bincount(bi, weights=centers[:, 1], minlength=n_barcodes) / safe_cnt
    found = counts > 0

    return pxl_col, pxl_row, found


def get_cellseg_projection(cloupe_obj):
    """Return spatial coordinates from CellSegs (Visium HD, cell-segmentation mode --
    a SpaceRanger 4.0+ analysis mode, distinct from binned mode, that assigns
    transcripts to individual cells via image-based nucleus/cell segmentation;
    each mode produces its own separate .cloupe file).

    Prefers the embedded GeoJSON polygon boundaries (see
    _cellseg_positions_from_geojson()) -- the exact cell shapes, not an
    approximation -- and computes each cell's true area centroid from them.
    Falls back to averaging the coarser Centers/Sizes rect decomposition
    (_cellseg_positions_from_rects()) for any barcode GeoJSON doesn't cover,
    or for the whole file if it has no GeoJSON field at all (older/unusual
    files; not observed in any real file checked so far, but not assumed
    universal either).

    Returns dict with keys: pxl_col, pxl_row, bin_size_px, microns_per_pixel.
    """
    cell_segs = cloupe_obj.index_block.get("CellSegs", [])
    if not cell_segs:
        return None

    cs = cell_segs[0]
    mpp = cs.get("MicronsPerPixel")
    if not mpp:
        return None

    barcodes = cloupe_obj.matrices[0]["Barcodes"]
    n_barcodes = cloupe_obj.matrices[0]["BarcodeCount"]

    pxl_col = np.full(n_barcodes, np.nan)
    pxl_row = np.full(n_barcodes, np.nan)
    found = np.zeros(n_barcodes, dtype=bool)

    geojson_field = cs.get("GeoJSON")
    if geojson_field is not None:
        pxl_col, pxl_row, found = _cellseg_positions_from_geojson(
            cloupe_obj, geojson_field, barcodes, n_barcodes
        )

    if not found.all():
        rect_col, rect_row, rect_found = _cellseg_positions_from_rects(
            cloupe_obj, cs, n_barcodes
        )
        # Only take rect positions that exist: for a barcode with no rects
        # either, _cellseg_positions_from_rects() reports 0/1 = 0.0, which
        # must not be copied in as if it were a real position.
        need = ~found & rect_found
        pxl_col[need] = rect_col[need]
        pxl_row[need] = rect_row[need]
        found = found | rect_found

    # Any barcode with no position from either source (never observed, but
    # not structurally impossible) stays NaN. Up to 0.4.0 it was reported
    # as (0, 0), a real-looking position at the image corner.
    n_missing = int((~found).sum())
    if n_missing:
        print(f"[cloupe] WARNING: {n_missing} cell(s) have no segmentation "
              "data; their position is NaN", flush=True)

    return {
        "pxl_col": pxl_col.tolist(),
        "pxl_row": pxl_row.tolist(),
        "bin_size_px": None,
        "microns_per_pixel": mpp,
    }


def get_spatial_projection(cloupe_obj):
    """Return spatial coordinate arrays and scale metadata.

    Tries the Visium HD 'Spatial' projection (binned mode) first, then falls
    back to CellSegs coordinates (cell-segmentation mode).

    Returns dict with keys: pxl_col, pxl_row, bin_size_px, microns_per_pixel,
    or None if no spatial information is found.
    All lists are aligned to the barcode order in cloupe_obj.matrices[0].
    """
    mpp = None
    for proj in cloupe_obj.index_block.get("Projections", []):
        if proj["Name"] == "Spatial":
            mpp = proj.get("MicronsPerPixel")
            break

    spatial = next(
        (p for p in cloupe_obj.projections if p["name"] == "Spatial"), None
    )
    if spatial is not None:
        coords = spatial["coordinates"]
        return {
            "pxl_col": coords[0],
            "pxl_row": coords[1],
            "bin_size_px": coords[2][0] if len(coords) > 2 else None,
            "microns_per_pixel": mpp,
        }

    return get_cellseg_projection(cloupe_obj)


def _spot_diam_from_spatial(spatial):
    """Effective bin size in native pixels, used as the px_per_bin reference
    scale by both extract_cloupe() and estimate_image_memory() -- factored
    out so the two can't silently diverge. bin_size_px (binned-mode files)
    is preferred; a nominal 10um-equivalent cell diameter (derived from
    microns_per_pixel) is the cell-segmentation-mode fallback, since those
    files have no fixed grid; 1.0 is the last-resort fallback when neither
    is available (no Spatial projection and no CellSegs coordinates).
    """
    mpp = spatial["microns_per_pixel"] if spatial else None
    bin_px = spatial["bin_size_px"] if spatial else None
    if bin_px is not None:
        return bin_px
    elif mpp:
        return 10.0 / mpp
    return 1.0


# ---------------------------------------------------------------------------
# array_row / array_col
# ---------------------------------------------------------------------------

# Visium HD barcodes encode their own grid position, e.g. "s_008um_00269_00526-1"
# -> row 269, col 526. Parsing this directly is exact (verified against a real
# paired SpaceRanger sample: 100% agreement across 472,752 spots), unlike
# round(pixel / bin_size_px), which was found to disagree with SpaceRanger's
# own array_row/array_col by several hundred bins -- SpaceRanger's grid isn't
# anchored at this package's stitched-image pixel origin. Non-HD barcodes
# (e.g. cell-segmentation "cellid_..." barcodes) don't match this pattern.
# For cell-segmentation data specifically, there IS no pixel-rounding
# fallback in practice: get_cellseg_projection() always returns
# bin_size_px=None (cell segments aren't laid out on any fixed grid), so
# array_row/array_col are unconditionally (0, 0) for every cell in a
# cell-segmented .cloupe file -- not an approximation, just not meaningful
# for this data type. Real spatial positions (pxl_row/pxl_col, obsm['spatial'])
# are unaffected and are what actually drives spot placement in plots.
_HD_BARCODE_RE = re.compile(r"^s_\d+um_(\d+)_(\d+)-\d+$")


def parse_array_position(barcode, pxl_row, pxl_col, bin_px):
    """Return (array_row, array_col) for one barcode.

    Prefers parsing the row/col directly out of a Visium HD barcode name;
    falls back to round(pixel / bin_size_px) for barcodes that aren't in
    that format (e.g. cell-segmentation data), or (0, 0) if neither is
    available.
    """
    m = _HD_BARCODE_RE.match(barcode)
    if m:
        return int(m.group(1)), int(m.group(2))
    if bin_px and np.isfinite(pxl_row) and np.isfinite(pxl_col):
        return int(round(pxl_row / bin_px)), int(round(pxl_col / bin_px))
    return 0, 0


# ---------------------------------------------------------------------------
# Clusterings
# ---------------------------------------------------------------------------

def read_clusterings(cloupe_obj):
    """Return dict: clustering_name -> list of cluster labels (str, or None).

    None marks a barcode with no assignment (a group key outside the
    clustering's groups list, -1 in practice). These are exactly the
    barcodes Space Ranger excluded from secondary analysis: on the public
    CRC sample all 517 of them are unassigned in all 10 clusterings, and
    they are the same 517 barcodes absent from the official
    analysis/clustering/*/clusters.csv and the official UMAP. Up to 0.4.0
    they were labelled "Unassigned", which made them look like an extra
    cluster; Space Ranger's own output omits them.
    """
    result = {}
    for cl in cloupe_obj.index_block.get("Clusterings", []):
        name = cl.get("Name", "Clustering")
        assign_info = cl.get("Assignments")
        if not assign_info:
            continue
        try:
            raw = cloupe_obj.read_block(
                assign_info["Start"], assign_info["End"]
            )
            n = assign_info["ArraySize"]
            keys = struct.unpack(f"{n}h", raw)

            meta = cloupe_obj.read_block(
                cl["Metadata"]["Start"], cl["Metadata"]["End"], as_json=True
            )
            groups = meta.get("groups", [])

            labels = [
                groups[k] if (k >= 0 and k < len(groups)) else None
                for k in keys
            ]
            result[name] = labels
        except Exception as exc:
            print(f"[cloupe] Warning: could not read clustering '{name}': {exc}",
                  flush=True)
    return result


# ---------------------------------------------------------------------------
# Non-spatial embeddings (UMAP, ...)
# ---------------------------------------------------------------------------

_SPATIAL_PROJECTIONS = ("spatial", "fiducials")


def get_embeddings(cloupe_obj):
    """Non-spatial projections as {name: float64 array (n_barcodes, ndim)}.

    Barcodes Space Ranger excluded from secondary analysis are stored in the
    .cloupe with an all-zero row; they are returned as NaN rows instead.
    Verified on the public CRC sample: its 517 all-zero UMAP rows are
    exactly the 517 barcodes absent from the official
    analysis/umap/gene_expression_2_components/projection.csv, and every
    other row matches the official UMAP to ~1e-15. (A genuine embedding
    point at exactly (0, 0) in float64 is not a practical concern.) Up to
    0.4.0 these barcodes were returned at (0, 0), where they drew a spurious
    point cloud at the origin.
    """
    result = {}
    for p in cloupe_obj.projections:
        if p["name"].lower() in _SPATIAL_PROJECTIONS:
            continue
        coords = np.column_stack(
            [np.asarray(p["coordinates"][d], dtype=np.float64) for d in range(p["ndim"])]
        )
        coords[np.all(coords == 0.0, axis=1)] = np.nan
        result[p["name"]] = coords
    return result


def in_secondary_analysis(embeddings, n_barcodes):
    """Boolean array: False for barcodes Space Ranger excluded from secondary
    analysis, i.e. NaN in every embedding. All True when there are no
    embeddings to judge by."""
    if not embeddings:
        return np.ones(n_barcodes, dtype=bool)
    excluded = np.ones(n_barcodes, dtype=bool)
    for coords in embeddings.values():
        excluded &= np.isnan(coords).all(axis=1)
    return ~excluded


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------

def read_provenance(cloupe_obj):
    """What the .cloupe itself records about where it came from.

    Returns a dict with keys sample_name, description, pipeline_name,
    pipeline_version, library_types, image_source. Any field the file does
    not record is None.

    Note: pipeline_version is None for every Space Ranger .cloupe checked so
    far (the CRC and Kidney public samples, Space Ranger 4.0.1, and an
    in-house 4.1.0 run): the field exists but is empty. The Space Ranger
    version therefore cannot be recovered from a .cloupe file and must come
    from the run's own outputs.
    """
    runs = getattr(cloupe_obj, "runs", None) or []
    run = runs[0] if runs else {}
    meta = run.get("Metadata") or {}
    raw = meta.get("RawPipelineMetadata") or {}
    loupe = meta.get("LoupeMetadata") or {}
    lib_types = loupe.get("LibraryTypes") or {}
    tiles = cloupe_obj.index_block.get("SpatialImageTiles") or []

    def _str_or_none(v):
        return v if isinstance(v, str) and v else None

    return {
        "sample_name": _str_or_none(run.get("Name")),
        "description": _str_or_none(run.get("Description")),
        "pipeline_name": _str_or_none(raw.get("PipelineName")),
        "pipeline_version": (_str_or_none(raw.get("PipelineVersion"))
                             or _str_or_none(loupe.get("PipelineVersion"))),
        "library_types": sorted(k for k, v in lib_types.items() if v) or None,
        "image_source": _str_or_none(tiles[0].get("Name")) if tiles else None,
    }


# ---------------------------------------------------------------------------
# Synthetic total rows
# ---------------------------------------------------------------------------

def exclude_synthetic_totals(feature_ids, feature_names, csr):
    """Drop the .cloupe format's built-in per-file total rows.

    Every .cloupe file's Matrices section appends synthetic rows after the
    real features -- one "type_sum_<FeatureType>" row per feature type and
    one "genome_sum_<Reference>" row per reference genome -- each holding
    that barcode's FULL total for the category, not a real gene's count.
    Left in, these silently inflate every downstream total (nCount /
    percent.mt) and show up as bogus "genes" (e.g. "type_sum_Gene
    Expression"). Verified against paired official SpaceRanger output: once
    these rows are excluded and the rest ID-aligned, every real (gene,
    barcode) count matches exactly -- this is a pure extra-rows issue, not a
    value-corruption one.

    Returns (feature_ids, feature_names, csr, excluded_ids) -- all three
    inputs filtered (or returned as-is, with excluded_ids == [], when there
    is nothing to drop).
    """
    real_mask = np.array([
        not (fid.startswith("type_sum_") or fid.startswith("genome_sum_"))
        for fid in feature_ids
    ])
    if real_mask.all():
        return feature_ids, feature_names, csr, []

    excluded = [fid for fid, keep in zip(feature_ids, real_mask) if not keep]
    feature_ids = [fid for fid, keep in zip(feature_ids, real_mask) if keep]
    feature_names = [fn for fn, keep in zip(feature_names, real_mask) if keep]
    return feature_ids, feature_names, csr[real_mask, :], excluded


# ---------------------------------------------------------------------------
# Main extraction function
# ---------------------------------------------------------------------------

def _fmt_num(v, decimals):
    """Fixed-point number for the CSV writers, or NA for NaN/None (NA is
    read as missing by both pandas.read_csv and R's read.csv defaults)."""
    if v is None or not np.isfinite(v):
        return "NA"
    return f"{v:.{decimals}f}"


def extract_cloupe(cloupe_path, outdir, include_image=True, version_check=True, px_per_bin=4.0):
    """Extract everything from a .cloupe file into outdir.

    Parameters
    ----------
    cloupe_path : str
        Path to the .cloupe file.
    outdir : str
        Output directory (created if it does not exist).
    include_image : bool
        Whether to stitch and save the tissue image.
    version_check : bool
        If True (default), raise UnvalidatedFormatVersionError when the
        file's internal format version(s) fall outside _TESTED_VERSIONS,
        before any data is extracted. Pass False to instead proceed anyway
        (the previous default behavior): a warning is still printed and
        recorded in format_info.json, but extraction continues -- the
        caller is then responsible for independently verifying the result.
    px_per_bin : float or None
        Target tissue-image resolution, as output pixels per finest-grid
        bin (or per nominal 10um cell for cell-segmentation-mode files,
        reusing the same fallback already used for spot_diameter_fullres).
        This is a continuous scale factor, not a literal per-bin pixel
        grid -- native bin size is itself non-integer in pixels, and the
        resulting downsample is one uniform resize across the whole image,
        not a re-tiling snapped to bin boundaries. Default 4.0 keeps the
        reconstructed image safely under both known crash thresholds
        (Pillow's decompression-bomb guard on reload; R's double-precision
        png::readPNG() memory expansion) even on multi-billion-pixel
        capture areas, while still exceeding SpaceRanger's own official
        hires-image convention (~2.33 px/bin on a real sample checked).
        Pass None for the old, only behavior: full native resolution, no
        resize -- real crash risk on large capture areas, opt in
        deliberately. Ignored when include_image=False. The requested
        resolution is never exceeded past native (silently clamped), so a
        value finer than the file's actual bin resolution just yields the
        native image rather than upsampling it.

    Returns
    -------
    str
        Path to outdir.

    Raises
    ------
    UnvalidatedFormatVersionError
        If version_check is True (the default) and the file reports a
        format version combination outside _TESTED_VERSIONS.
    ValueError
        If px_per_bin is not None and <= 0.
    """
    if px_per_bin is not None and px_per_bin <= 0:
        raise ValueError(
            f"px_per_bin must be > 0 (or None for native resolution), got {px_per_bin}"
        )
    import logging
    logging.getLogger().setLevel(logging.WARNING)

    os.makedirs(outdir, exist_ok=True)

    print(f"[cloupe] Loading {os.path.basename(cloupe_path)} ...", flush=True)
    cl = Cloupe(cloupe_path, load_csr=True)

    # Check internal format versions against the known-tested set before
    # trusting anything else in the file. By default this is a hard stop --
    # the parser may well still be correct, but that hasn't been checked,
    # and silently guessing is exactly the failure mode a data-recovery tool
    # shouldn't have. version_check=False downgrades this to a warning and
    # puts the responsibility explicitly on the caller.
    fmt_info = check_format_version(cl)
    fmt_info["provenance"] = read_provenance(cl)
    for w in fmt_info["warnings"]:
        print(f"[cloupe] WARNING: {w}", flush=True)
    format_info_path = os.path.join(outdir, "format_info.json")
    with open(format_info_path, "w") as f:
        json.dump(fmt_info, f, indent=2)
    if fmt_info["warnings"] and version_check:
        raise UnvalidatedFormatVersionError(
            f"{os.path.basename(cloupe_path)} reports .cloupe format version(s) "
            "that have not been validated against real paired SpaceRanger "
            "output:\n" + "\n".join(f"  - {w}" for w in fmt_info["warnings"]) +
            "\nThe parser may still be correct -- it just hasn't been checked "
            "for this specific version combination. Pass version_check=False "
            "to extract_cloupe() to proceed anyway; you are then responsible "
            "for independently verifying the result before trusting it. "
            f"(Detected versions were written to {format_info_path}.)"
        )

    matrix = cl.matrices[0]
    barcodes = matrix["Barcodes"]
    feature_ids = matrix["FeatureIds"]
    feature_names = matrix["FeatureNames"]
    n_features = matrix["FeatureCount"]
    n_barcodes = matrix["BarcodeCount"]

    # Structural sanity checks: catch a mis-parsed file (wrong offsets from an
    # unexpected format revision) as an immediate, specific error rather than
    # a downstream object that looks fine until someone notices the biology
    # is wrong.
    assert len(feature_ids) == n_features, \
        f"FeatureCount ({n_features}) != len(FeatureIds) ({len(feature_ids)})"
    assert len(feature_names) == n_features, \
        f"FeatureCount ({n_features}) != len(FeatureNames) ({len(feature_names)})"
    assert len(barcodes) == n_barcodes, \
        f"BarcodeCount ({n_barcodes}) != len(Barcodes) ({len(barcodes)})"
    assert matrix["CSR"].shape == (n_features, n_barcodes), \
        f"CSR shape {matrix['CSR'].shape} != (FeatureCount, BarcodeCount) ({n_features}, {n_barcodes})"

    feature_ids, feature_names, csr_real, excluded = exclude_synthetic_totals(
        feature_ids, feature_names, matrix["CSR"]
    )
    if excluded:
        print(f"[cloupe] Excluding {len(excluded)} synthetic total row(s): "
              f"{excluded}", flush=True)
        n_features = len(feature_ids)

    print(f"[cloupe] {n_features:,} features x {n_barcodes:,} barcodes", flush=True)

    # Count matrix (Features x Barcodes -> int32)
    csr_int = csr_real.astype(np.int32)
    mtx_path = os.path.join(outdir, "matrix.mtx")
    scipy.io.mmwrite(mtx_path, csr_int)
    with open(mtx_path, "rb") as fin, \
         gzip.open(mtx_path + ".gz", "wb") as fout:
        fout.write(fin.read())
    os.remove(mtx_path)

    # Barcodes
    with gzip.open(os.path.join(outdir, "barcodes.tsv.gz"), "wt") as f:
        f.write("\n".join(barcodes) + "\n")

    # Features
    with gzip.open(os.path.join(outdir, "features.tsv.gz"), "wt") as f:
        for fid, fname in zip(feature_ids, feature_names):
            f.write(f"{fid}\t{fname}\tGene Expression\n")

    # Spatial coordinates -> tissue_positions.csv
    spatial = get_spatial_projection(cl)
    if spatial:
        assert len(spatial["pxl_col"]) == n_barcodes and len(spatial["pxl_row"]) == n_barcodes, \
            "Spatial projection coordinate count does not match BarcodeCount"
    mpp = spatial["microns_per_pixel"] if spatial else None
    bin_px = spatial["bin_size_px"] if spatial else None

    with open(os.path.join(outdir, "tissue_positions.csv"), "w") as f:
        f.write("barcode,in_tissue,array_row,array_col,"
                "pxl_row_in_fullres,pxl_col_in_fullres\n")
        if spatial:
            pxl_col = spatial["pxl_col"]
            pxl_row = spatial["pxl_row"]
            for i, bc in enumerate(barcodes):
                pc = pxl_col[i]
                pr = pxl_row[i]
                ar, ac = parse_array_position(bc, pr, pc, bin_px)
                f.write(f"{bc},1,{ar},{ac},{_fmt_num(pr, 4)},{_fmt_num(pc, 4)}\n")
        else:
            for bc in barcodes:
                f.write(f"{bc},1,0,0,0.0,0.0\n")

    img_dims = None
    for ts in cl.index_block.get("SpatialImageTiles", []):
        img_dims = ts.get("Dims")
        break

    spot_diam = _spot_diam_from_spatial(spatial)

    # Tissue image. Stitched (and, by default, downsampled) BEFORE scale
    # factors are written below, so tissue_hires_scalef/tissue_lowres_scalef
    # can be derived from the image actually produced, not assumed.
    img = None
    if include_image:
        target_size = target_image_size(img_dims, spot_diam, px_per_bin)
        print("[cloupe] Stitching image tiles ...", flush=True)
        img = stitch_tiles(cl, target_size=target_size)
        if img is None:
            print("[cloupe] No image tiles found or Pillow unavailable", flush=True)

    # Scale factors -> scalefactors_json.json
    #
    # tissue_hires_scalef/tissue_lowres_scalef are both set to the SAME
    # value, computed from the actual stitched image above: this package
    # only ever extracts and stores ONE raster, registered under both keys
    # (still no real two-tier hires/lowres system -- that stays out of
    # scope), so both scale factors always describe that one raster's
    # actual relationship to the pxl_row/pxl_col (native full-res) pixel
    # space. This used to be hardcoded to 1.0 because the one stored raster
    # was always native resolution (genuinely scale 1.0); now that
    # px_per_bin can make it smaller, the scale factor is computed to match
    # whatever was actually produced -- 1.0 remains correct, and is what's
    # written, whenever include_image=False, stitching found no tiles, or
    # px_per_bin=None (native) was requested.
    hires_sf = (img.size[0] / img_dims[0]) if (img is not None and img_dims) else 1.0
    sf = {
        "tissue_hires_scalef": hires_sf,
        "tissue_lowres_scalef": hires_sf,
        "fiducial_diameter_fullres": spot_diam,
        "spot_diameter_fullres": spot_diam,
        "microns_per_pixel": mpp,
        "bin_size_um": (mpp * bin_px) if (mpp and bin_px) else None,
    }
    if img_dims:
        sf["image_width_px"]  = img_dims[0]
        sf["image_height_px"] = img_dims[1]

    with open(os.path.join(outdir, "scalefactors_json.json"), "w") as f:
        json.dump(sf, f, indent=2)

    if img is not None:
        img.save(os.path.join(outdir, "tissue_hires_image.png"))
        w, h = img.size
        print(f"[cloupe] Image saved: {w}x{h} px", flush=True)

    # Non-spatial projections (UMAP, tSNE, ...). Barcodes excluded from
    # Space Ranger's secondary analysis are NaN -> written as NA.
    embeddings = get_embeddings(cl)
    if embeddings:
        with open(os.path.join(outdir, "projections.csv"), "w") as f:
            header = ["barcode"]
            for name, coords in embeddings.items():
                for d in range(coords.shape[1]):
                    header.append(f"{name}_{d + 1}")
            f.write(",".join(header) + "\n")
            for i, bc in enumerate(barcodes):
                row = [bc]
                for coords in embeddings.values():
                    row.extend(_fmt_num(v, 6) for v in coords[i])
                f.write(",".join(row) + "\n")
        n_excl = int((~in_secondary_analysis(embeddings, n_barcodes)).sum())
        if n_excl:
            print(f"[cloupe] {n_excl:,} barcode(s) were excluded from Space Ranger's "
                  "secondary analysis (no UMAP/clustering; set to NA)", flush=True)

    # Spaceranger clusterings (None = unassigned -> NA)
    clusterings = read_clusterings(cl)
    if clusterings:
        cl_names = list(clusterings.keys())
        with open(os.path.join(outdir, "clusterings.csv"), "w") as f:
            f.write("barcode," + ",".join(cl_names) + "\n")
            for i, bc in enumerate(barcodes):
                row = [bc] + [
                    "NA" if clusterings[n][i] is None else clusterings[n][i]
                    for n in cl_names
                ]
                f.write(",".join(row) + "\n")

    # User cell tracks
    if cl.has_celltracks:
        ct_names = [t["Name"] for t in cl.celltracks]
        ct_values = [t["Values"] for t in cl.celltracks]
        with open(os.path.join(outdir, "celltracks.csv"), "w") as f:
            f.write("barcode," + ",".join(ct_names) + "\n")
            for i, bc in enumerate(barcodes):
                row = [bc] + [str(ct_values[j][i]) for j in range(len(ct_names))]
                f.write(",".join(row) + "\n")

    print(f"[cloupe] Done -> {outdir}", flush=True)
    return outdir


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(
            "Usage: python -m cloupe_extract.extract <cloupe_path> <outdir> "
            "[--no-version-check] [--px-per-bin=<N>|native]"
        )
        sys.exit(1)
    _version_check = "--no-version-check" not in sys.argv[3:]
    _px_per_bin = 4.0
    for _arg in sys.argv[3:]:
        if _arg.startswith("--px-per-bin="):
            _val = _arg.split("=", 1)[1]
            _px_per_bin = None if _val == "native" else float(_val)
    extract_cloupe(sys.argv[1], sys.argv[2], version_check=_version_check, px_per_bin=_px_per_bin)
