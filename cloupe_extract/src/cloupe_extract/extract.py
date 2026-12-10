"""
Read 10x Genomics .cloupe files: count matrix, spatial positions, tissue
image, embeddings, Space Ranger clusterings and Loupe Browser annotations.

Usage (library):
    from cloupe_extract import read_cloupe
    data = read_cloupe("sample.cloupe")      # CloupeData, all in memory

    # Or write the same data out as Space Ranger-convention files:
    from cloupe_extract import extract_cloupe
    extract_cloupe("sample.cloupe", "/path/to/outdir")

    # If the file reports an unvalidated internal format version, both raise
    # UnvalidatedFormatVersionError instead of guessing. Opt in to
    # warn-and-proceed explicitly:
    read_cloupe("sample.cloupe", version_check=False)

    # The tissue image (include_image=True, the default) is reconstructed at
    # 2 microns per pixel by default, not native resolution -- large capture
    # areas can be multi-billion-pixel at native, a real crash risk both here
    # and for downstream consumers. um_per_px=None gives full native
    # resolution; stitch_tiles(..., region=...) reconstructs just a window of
    # it.

Usage (CLI):
    python -m cloupe_extract.extract <cloupe_path> <outdir> [--no-version-check] [--um-per-px=<N>|native]

read_cloupe() returns a CloupeData (see cloupe_extract.model); it is what
loupe2py (Python, AnnData) and Loupe2R (R, Seurat, via reticulate) both
build their objects from. Up to 0.4.0 both instead re-read text files
written by extract_cloupe(), which was slow (minutes for a large matrix),
lossy (positions rounded to 4 decimals) and fragile (unquoted CSV,
type-inferred re-reads). Files written by extract_cloupe() /
write_cloupe_data():

    matrix.mtx.gz            sparse count matrix (Market Exchange format)
    barcodes.tsv.gz          barcode list (one per line)
    features.tsv.gz          feature table (id, name, type)
    tissue_positions.csv     spatial coordinates (full precision)
    scalefactors_json.json   scale factors for image alignment
    tissue_hires_image.png   stitched tissue image (if tiles present)
    projections.csv          UMAP and other embeddings (empty for barcodes
                             Space Ranger excluded from secondary analysis)
    clusterings.csv          Space Ranger graph and k-means cluster labels
                             (empty for the same excluded barcodes)
    celltracks.csv           user-created annotations (if any)
    format_info.json         detected .cloupe format versions, any
                             unvalidated-version warnings (written even when
                             version_check=True raises), and "provenance":
                             what the file records about its own origin

Requires: numpy, scipy, Pillow. The .cloupe binary parser (cellgeni/cloupe)
is vendored in cloupe_extract._vendor.cloupe, with documented local
modifications -- no external install or path configuration needed.

This module is deliberately framework-agnostic: it has no knowledge of
Seurat, AnnData, or any other downstream object model.
"""

import csv
import functools
import gzip
import io
import json
import os
import re
import sys
import time
import warnings

import numpy as np
import scipy.io
import scipy.sparse

try:
    from PIL import Image
    _HAS_PILLOW = True
except ImportError:
    _HAS_PILLOW = False

from ._vendor.cloupe import Cloupe
from ._matrix import read_counts_csc
from .model import CellBoundaries, CloupeData, Labels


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
# 1.1.0, 1.3.0, 2.0.0, 2.0.1, 2.1.0, 3.1.2, 4.0.1, 4.1.0 on public 10x samples
# (paper/results/tableS1.md); 3.0.0 only on in-house paired data.
_TESTED_VERSIONS = {
    # 9.0.0/8.0.0: Visium HD (Space Ranger 3.1.2-4.1.0). 4.1.0/5.1.0/6.2.0/6.4.0/
    # 6.5.0: 55 um Visium v1 and CytAssist 6.5/11 mm (Space Ranger 1.1.0, 1.3.0,
    # 2.0.0, 2.0.1, 2.1.0).
    "container": {"9.0.0", "8.0.0", "6.5.0", "6.4.0", "6.2.0", "5.1.0", "4.1.0"},
    "run": {"3.0.0"},
    "matrix": {"6.3.0", "6.2.0", "3.0.0"},
    "projection": {"4.1.0"},
}


class UnsupportedLayoutError(RuntimeError):
    """Raised when a .cloupe file's data layout is one cloupe_extract does
    not yet handle correctly (see detect_layout()), as opposed to an
    unvalidated format version. Pass layout_check=False to read_cloupe() to
    proceed anyway (for validation work); the message says what would be
    wrong.
    """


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

def target_image_size(img_dims, mpp, um_per_px):
    """Compute the (width, height) stitch_tiles() should target for a given
    um_per_px request, or None for native resolution (no resize).

    mpp is the native image's microns per pixel (the file's own
    MicronsPerPixel; see _mpp_from_index()). um_per_px is the requested
    physical resolution, the same for every data layout (bins, cells, 55 um
    spots); the result is one uniform resize of the whole image. None for
    either means native resolution.

    The max(1.0, ...) clamp below is load-bearing: without it, a um_per_px
    finer than the native image would request an UPSAMPLED,
    larger-than-native canvas, defeating the entire point of this parameter.
    It also makes this a no-op (native resolution) for any image whose
    native resolution is already coarser than the request -- e.g. a 3 um/px
    native image under the default 2 um/px stays at native.
    """
    if not img_dims or um_per_px is None or not mpp:
        return None
    downsample_factor = max(1.0, um_per_px / mpp)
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


# PIL modes of high-bit-depth grayscale tiles (16-bit fluorescence channels).
_HIGH_DEPTH_MODES = ("I;16", "I;16B", "I;16L", "I;16N", "I", "F")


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


def stitch_tiles(cloupe_obj, target_level=None, target_size=None, region=None, tile_set=0):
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
    tile_set : int
        Which SpatialImageTiles entry to stitch (default 0). Multichannel
        fluorescence images store one tile set per channel; use
        stitch_image() for their colour composite.

    Returns
    -------
    PIL.Image, or None if no tiles are present or Pillow is missing. Mode
    "RGB" for 8-bit tiles (brightfield, and 8-bit fluorescence channels,
    which are grayscale stored as RGB); mode "F" (float32, the tiles' own
    intensity units) for 16-bit grayscale tiles, as found in 16-bit
    fluorescence images. stitch_image() turns either into a display RGB.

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
    if len(tile_sets) <= tile_set:
        return None

    ts = tile_sets[tile_set]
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
    high_depth = False
    for key, col, row in tile_keys:
        info = tiles[key]
        tile_img = Image.open(io.BytesIO(
            cloupe_obj.read_block(info["Start"], info["End"])
        ))
        if canvas is None:
            # Mode comes from the source tiles. 8-bit modes ("RGB", "P",
            # "L") are normalized to RGB after stitching, below. 16-bit
            # grayscale tiles (fluorescence channels, e.g. "I;16") are kept
            # at full depth in a float canvas: converting them to RGB would
            # clip every value above 255.
            high_depth = tile_img.mode in _HIGH_DEPTH_MODES
            canvas = Image.new("F" if high_depth else tile_img.mode, (level_w, level_h))
        if high_depth:
            tile_img = tile_img.convert("I").convert("F")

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
    # a consistent array shape regardless of the (8-bit) source tile mode.
    # High-bit-depth canvases stay mode "F", in the tiles' own units.
    if not high_depth:
        canvas = canvas.convert("RGB")

    if resize_to is not None:
        # Resize exactly the region's extent in this level's pixel grid, not
        # the whole canvas: level pixel i covers native [i*d, (i+1)*d), so a
        # level is ceil(native/d) px with a partial last pixel, and the canvas
        # was rounded outward to whole level pixels. Resizing the canvas as a
        # whole stretched those fractions across the image -- up to d native
        # px of drift at the far edge (8.9 px on a public CytAssist file,
        # 0.7 px on the CRC hires-size image).
        size = (max(1, round(resize_to[0])), max(1, round(resize_to[1])))
        box = (rx0 / d - lx0, ry0 / d - ly0, rx1 / d - lx0, ry1 / d - ly0)
        if size != (level_w, level_h) or box != (0, 0, level_w, level_h):
            canvas = canvas.resize(size, Image.LANCZOS, box=box)

    return canvas


class TileReader:
    """Reads single tissue-image tiles from a .cloupe file on demand.

    Holds only the file path and the tile index -- no open file handle, no
    pixel data -- so it is cheap and picklable: suitable as the source of
    lazily evaluated (e.g. dask) arrays over a multi-billion-pixel image.
    read_tile() returns a tile's own content only (Deep Zoom overlap
    stripped, see _tile_layout()), so tiles abut exactly: tile (col, row) of
    a level covers that level's pixels starting at
    (row * tile_size, col * tile_size). Level `max_level` is native
    resolution; each level below halves it (rounding up).
    """

    def __init__(self, cloupe_path, tile_set):
        self.cloupe_path = cloupe_path
        self.width, self.height = (int(v) for v in tile_set["Dims"])
        self.tile_size = int(tile_set["TileSize"])
        self.overlap = int(tile_set.get("TileOverlap", 0) or 0)
        self.name = tile_set.get("Name")
        self.tiles = {k: (int(v["Start"]), int(v["End"]))
                      for k, v in (tile_set.get("Tiles") or {}).items()}
        self.levels = sorted({int(k.split("/")[0]) for k in self.tiles})

    @classmethod
    def from_cloupe(cls, cloupe_obj, cloupe_path=None, tile_set=0):
        """TileReader for one of a parsed Cloupe object's tile sets (the
        first by default; multichannel fluorescence images have one per
        channel, see image_channels()), or None if there is no such image."""
        tile_sets = cloupe_obj.index_block.get("SpatialImageTiles") or []
        if len(tile_sets) <= tile_set or not tile_sets[tile_set].get("Tiles"):
            return None
        return cls(cloupe_path or cloupe_obj.cloupe_path, tile_sets[tile_set])

    @property
    def max_level(self):
        return self.levels[-1]

    def level_size(self, level):
        """(width, height) of a pyramid level in that level's own pixels."""
        d = 2 ** (self.max_level - level)
        return -(-self.width // d), -(-self.height // d)

    def level_grid(self, level):
        """(n_cols, n_rows) of tiles covering a level."""
        w, h = self.level_size(level)
        return -(-w // self.tile_size), -(-h // self.tile_size)

    def read_tile(self, level, col, row):
        """The tile's own content, clipped to the level's bounds: a uint8
        (height, width, 3) RGB array, or for a 16-bit fluorescence channel a
        uint16 (height, width) array at full depth. None if the pyramid has
        no such tile."""
        key = f"{level}/{col}_{row}.png"
        if key not in self.tiles:
            return None
        start, end = self.tiles[key]
        with open(self.cloupe_path, "rb") as f:
            f.seek(start)
            data = f.read(end - start)
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        img = Image.open(io.BytesIO(data))
        x0, y0, lead_x, lead_y = _tile_layout(self.tile_size, self.overlap, col, row)
        lw, lh = self.level_size(level)
        w = min(self.tile_size, lw - x0, img.width - lead_x)
        h = min(self.tile_size, lh - y0, img.height - lead_y)
        if img.mode in _HIGH_DEPTH_MODES:
            # 16-bit fluorescence channel: keep every bit (2-D uint16)
            arr = np.asarray(img)
            return arr[lead_y:lead_y + h, lead_x:lead_x + w].astype(np.uint16)
        img = img.convert("RGB")
        return np.asarray(img.crop((lead_x, lead_y, lead_x + w, lead_y + h)), dtype=np.uint8)

    @property
    def dtype(self):
        """numpy dtype read_tile() returns: uint16 (2-D tiles) for 16-bit
        fluorescence channels, otherwise uint8 (H x W x 3 RGB). Found by
        decoding one tile, once."""
        if getattr(self, "_dtype", None) is None:
            key = next(iter(self.tiles))
            start, end = self.tiles[key]
            with open(self.cloupe_path, "rb") as f:
                f.seek(start)
                data = f.read(end - start)
            if data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            mode = Image.open(io.BytesIO(data)).mode
            self._dtype = np.dtype(np.uint16 if mode in _HIGH_DEPTH_MODES else np.uint8)
        return self._dtype


def image_channels(cloupe_obj):
    """The tissue image's channels, joining the file's SpatialImages,
    SpatialImageTiles and SpatialImageSettings sections by UUID.

    Brightfield (H&E) and pre-colourised images are one channel: one RGB
    tile set. Multichannel fluorescence (IF) images supplied as a
    multi-page TIFF are stored as one SpatialImages entry per channel (Type
    "fluorescent", Channel 0..n-1), each with its own tile set of 8-bit
    grayscale tiles (stored as RGB with equal planes) and a
    SpatialImageSettings entry holding Loupe Browser's display colour and
    channel name, e.g. {"colorize": "#00ff00", "name": "Channel 1"}.
    Confirmed on the public Visium_FFPE_Mouse_Brain_IF sample (Space
    Ranger 1.3.0).

    Returns a list of dicts ordered by channel: index, name, color (hex
    string or None), type ("fluorescent", or the file's own type field, or
    None), tile_set (index into SpatialImageTiles). Empty if the file has
    no image tiles.
    """
    ib = cloupe_obj.index_block
    tile_sets = ib.get("SpatialImageTiles") or []
    if not tile_sets:
        return []
    images = {im.get("Uuid"): im for im in (ib.get("SpatialImages") or [])}
    settings = {}
    for st in ib.get("SpatialImageSettings") or []:
        contents = st.get("Contents")
        if isinstance(contents, dict) and "Start" in contents:
            try:
                settings[st.get("ParentUuid")] = cloupe_obj.read_block(
                    contents["Start"], contents["End"], as_json=True)
            except Exception:
                pass
    channels = []
    for i, ts in enumerate(tile_sets):
        im = images.get(ts.get("ParentUuid"), {})
        st = settings.get(ts.get("ParentUuid"), {})
        channels.append({
            "index": im.get("Channel") if im.get("Channel") is not None else i,
            "name": st.get("name") or im.get("Name") or ts.get("Name") or f"Channel {i + 1}",
            "color": st.get("colorize"),
            "type": im.get("Type"),
            "tile_set": i,
        })
    channels.sort(key=lambda c: (c["index"], c["tile_set"]))
    return channels


def is_multichannel_fluorescence(channels):
    return len(channels) > 1 and all(c["type"] == "fluorescent" for c in channels)


def _hex_to_rgb(color, default=(255, 255, 255)):
    if not isinstance(color, str) or not re.fullmatch(r"#?[0-9a-fA-F]{6}", color):
        return default
    color = color.lstrip("#")
    return tuple(int(color[k:k + 2], 16) for k in (0, 2, 4))


def stitch_image(cloupe_obj, target_level=None, target_size=None, region=None):
    """The tissue image as a single RGB picture: stitch_tiles() for
    brightfield and single-image files; for multichannel fluorescence, the
    additive colour composite of all channels using each channel's own
    display colour from the file (what Loupe Browser shows).

    Each channel is scaled linearly to [0, 1] before compositing: 8-bit
    channels by 255; 16-bit channels from 0 to the channel's own maximum
    (in the reconstructed image). That is the mapping Space Ranger uses for
    its own tissue_hires_image.png: on the public 16-bit
    Visium_HD_Human_Breast_Cancer_FFPE sample each official plane is linear
    in its channel (r ~0.998) with a 255-point within ~5% of that channel's
    maximum; on the 8-bit Visium_FFPE_Mouse_Brain_IF sample each official
    plane correlates r ~0.98 with the matching channel, with the same
    channel-to-colour assignment. Up to cloupe_extract 0.4.0 only the first
    channel was returned, rendered gray -- and a 16-bit channel was clipped
    at 255 on its way to RGB.
    """
    channels = image_channels(cloupe_obj)
    if not is_multichannel_fluorescence(channels):
        img = stitch_tiles(cloupe_obj, target_level=target_level,
                           target_size=target_size, region=region)
        if img is not None and img.mode == "F":   # single 16-bit channel
            unit = _unit_scale(np.asarray(img, dtype=np.float32))
            img = Image.fromarray((unit * 255).astype(np.uint8), "L").convert("RGB")
        return img
    acc = None
    for ch in channels:
        img = stitch_tiles(cloupe_obj, target_level=target_level, target_size=target_size,
                           region=region, tile_set=ch["tile_set"])
        if img is None:
            continue
        if img.mode == "F":
            unit = _unit_scale(np.asarray(img, dtype=np.float32))
        else:
            unit = np.asarray(img, dtype=np.uint8)[..., 0].astype(np.float32) / 255.0
        if acc is None:
            acc = np.zeros(unit.shape + (3,), dtype=np.float32)
        acc += unit[..., None] * np.array(_hex_to_rgb(ch["color"]), dtype=np.float32)
        del unit, img
    if acc is None:
        return None
    np.clip(acc, 0, 255, out=acc)
    return Image.fromarray(acc.astype(np.uint8), "RGB")


def _unit_scale(a):
    """Linear 0 -> 0, max -> 1 (negative LANCZOS ringing clipped to 0)."""
    mx = float(a.max()) if a.size else 0.0
    out = a / mx if mx > 0 else np.zeros_like(a)
    return np.clip(out, 0.0, 1.0)


def estimate_image_memory(cloupe_path, um_per_px=(None, 0.5, 1.0, 2.0, 4.0, 8.0),
                           version_check=True):
    """Scope tissue-image memory cost across candidate um_per_px values,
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
      Loupe2R, which holds the image as an R double array (8 bytes per
      pixel channel; converted from Python in row blocks, so the final array
      is the peak): final width x height x 3 channels x 8 bytes.

    Parameters
    ----------
    cloupe_path : str
    um_per_px : iterable of (float or None)
        Candidate resolutions to report on, in microns per pixel, as
        read_cloupe()'s um_per_px. None means native (no resize).
    version_check : bool
        Same meaning as extract_cloupe()'s. Still enforced here: img_dims
        and microns per pixel come from the same sections a bad
        format-version guess could get wrong just as easily as the heavier
        extraction path.

    Returns
    -------
    list of dict, one per requested um_per_px (input order preserved), each
    with keys: um_per_px, image_size (width, height tuple), clamped_to_native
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
    mpp = _mpp_from_index(cl)

    results = []
    for upp in um_per_px:
        target_size = target_image_size(img_dims, mpp, upp)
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
            "um_per_px": upp,
            "image_size": (final_w, final_h),
            "clamped_to_native": upp is not None and (final_w, final_h) == (img_w, img_h),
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


def _ragged_polygon_centroids(x, y, offsets):
    """True area centroids of many polygon rings at once (vectorized
    shoelace formula); same result as _polygon_centroid() per ring, up to
    floating-point summation order.

    Rings are given as ragged arrays: ring k is x[offsets[k]:offsets[k+1]].
    Every ring must have at least one vertex. Closed or open rings both
    work (a repeated closing vertex contributes a zero-length edge).
    Degenerate (zero-area) rings fall back to the plain vertex average,
    as in _polygon_centroid().
    """
    starts = offsets[:-1]
    lengths = np.diff(offsets)
    # Work relative to each ring's first vertex: with raw coordinates of
    # ~1e4 px the cross products are ~1e8 and cancel badly (~1e-8 px error);
    # shifted, they are small and the result is as exact as float64 allows.
    x_ref = np.repeat(x[starts], lengths)
    y_ref = np.repeat(y[starts], lengths)
    x = x - x_ref
    y = y - y_ref
    # Index of each vertex's successor, wrapping each ring's last vertex
    # back to its own first.
    nxt = np.arange(1, len(x) + 1)
    nxt[offsets[1:] - 1] = starts
    x2, y2 = x[nxt], y[nxt]
    cross = x * y2 - x2 * y
    area2 = np.add.reduceat(cross, starts)
    cx_num = np.add.reduceat((x + x2) * cross, starts)
    cy_num = np.add.reduceat((y + y2) * cross, starts)
    degenerate = np.abs(area2) < 1e-9
    safe = np.where(degenerate, 1.0, area2)
    cx = cx_num / (3 * safe)
    cy = cy_num / (3 * safe)
    if degenerate.any():
        cx[degenerate] = (np.add.reduceat(x, starts) / lengths)[degenerate]
        cy[degenerate] = (np.add.reduceat(y, starts) / lengths)[degenerate]
    return cx + x_ref[starts], cy + y_ref[starts]


_GEOJSON_RING = re.compile(
    rb'"coordinates":\[\[\[([^\]]*(?:\],\[[^\]]*)*)\]\]\]\},"properties":\{[^{}]*?"cell_id":(\d+)[,}]'
)


def _geojson_rings_fast(raw):
    """Exterior rings and cell ids from Space Ranger's cell-segmentation
    GeoJSON, without building Python objects for every vertex.

    json.loads() of the whole FeatureCollection costs ~6 KB of Python
    objects per cell (0.9 GB transient for the 148k-cell Kidney sample,
    ~8 GB for the 1.3M-cell 11 mm sample, on top of the count matrix).
    Space Ranger writes compact, completely regular GeoJSON: one
    single-ring Polygon per feature, '"coordinates":[[[x,y],...]]}' then
    '"properties":{...,"cell_id":N}'. A regex finds each ring and its cell
    id, and one np.fromstring() call parses every coordinate (the same
    correctly rounded decimal -> float64 conversion as json.loads, checked
    bit-for-bit on the real files).

    Returns None -- the caller falls back to json.loads -- unless the text
    is exactly that shape: as many matches as features, Polygons and cell
    ids, no MultiPolygons or holes, and exactly two numbers per vertex.
    """
    n_feat = raw.count(b'"Feature"')
    if (not n_feat or raw.count(b'"Polygon"') != n_feat or raw.count(b'"cell_id"') != n_feat
            or b"MultiPolygon" in raw or b"]],[[" in raw):
        return None
    spans, ids = [], []
    for m in _GEOJSON_RING.finditer(raw):
        spans.append(m.span(1))
        ids.append(int(m.group(2)))
    if len(spans) != n_feat:
        return None
    # "x,y],[x,y],...,[x,y": vertices = '[' count + 1
    lengths = np.fromiter((raw.count(b"[", a, b) + 1 for a, b in spans),
                          dtype=np.int64, count=len(spans))
    text = b" ".join(raw[a:b] for a, b in spans).translate(_RING_TO_SPACES)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # a short read is caught by the count check
        nums = np.fromstring(text, dtype=np.float64, sep=" ")
    del text
    if nums.size != 2 * int(lengths.sum()):
        return None
    offsets = np.zeros(len(spans) + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    xy = nums.reshape(-1, 2)
    return (np.array(ids, dtype=np.int64), offsets,
            np.ascontiguousarray(xy[:, 0]), np.ascontiguousarray(xy[:, 1]))


_RING_TO_SPACES = bytes.maketrans(b"[],", b"   ")


def _geojson_rings_json(raw):
    """General path for _cellseg_positions_from_geojson(): json.loads().
    Same return value as _geojson_rings_fast(); features that aren't
    non-empty Polygons with a cell id are skipped."""
    gj = json.loads(raw)
    ids, rings = [], []
    for feat in gj.get("features", []):
        geom = feat.get("geometry") or {}
        if geom.get("type") != "Polygon" or not geom.get("coordinates"):
            continue
        cid = (feat.get("properties") or {}).get("cell_id")
        if not isinstance(cid, int):
            continue
        ids.append(cid)
        rings.append(geom["coordinates"][0])
    del gj
    lengths = np.fromiter((len(r) for r in rings), dtype=np.int64, count=len(rings))
    offsets = np.zeros(len(rings) + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    flat = np.fromiter((c for r in rings for pt in r for c in pt[:2]),
                       dtype=np.float64, count=2 * int(offsets[-1])).reshape(-1, 2)
    return (np.array(ids, dtype=np.int64), offsets,
            np.ascontiguousarray(flat[:, 0]), np.ascontiguousarray(flat[:, 1]))


def _cellseg_positions_from_geojson(cloupe_obj, geojson_field, barcodes, n_barcodes):
    """Per-cell true area centroids, and the polygons themselves, from
    CellSegs' embedded GeoJSON boundaries.

    This is the exact, complete cell-boundary data SpaceRanger's own official
    pipeline uses -- confirmed byte-identical (coordinate-for-coordinate) to
    real paired segmented_outputs/cell_segmentations.geojson on a real Visium
    HD sample. Distinct from the coarser Centers/Sizes rect decomposition
    below: rects are a compact, lossy tiling of each cell's mask (~2.1M rects
    for ~148k cells in that sample) that only covers ~69% of the 2 um bins
    SpaceRanger itself assigns to a cell; a naive rect-center average is
    biased by that missing coverage. The polygon boundary has no such gap.

    Parsed once into ragged arrays (one exterior ring per cell; every real
    file checked has only single-ring Polygons), from which both the
    centroids and the CellBoundaries are built. Polygons for cells with no
    barcode in the matrix (Space Ranger filtered them out; 5 of 148,061 on
    the Kidney sample) are skipped. If a cell id somehow appeared twice, the
    later polygon wins.

    Returns (pxl_col, pxl_row, found, boundaries): float arrays of length
    n_barcodes; found[i] is False where barcode i has no matching polygon
    (caller should fall back to the rect-based estimate for those);
    boundaries is a CellBoundaries ordered by barcode index.
    """
    raw = cloupe_obj.read_block(geojson_field["Start"], geojson_field["End"])
    parsed = _geojson_rings_fast(raw)
    if parsed is None:
        parsed = _geojson_rings_json(raw)
    del raw
    cell_ids, ring_offsets, ring_x, ring_y = parsed

    # Map each barcode's own encoded cell id -> its index, parsed from the
    # barcode string itself rather than reconstructed, so this doesn't
    # depend on assuming a fixed zero-pad width or "-1" suffix.
    cellid_to_idx = {}
    for i, bc in enumerate(barcodes):
        m = re.match(r"^cellid_(\d+)-\d+$", bc)
        if m:
            cellid_to_idx[int(m.group(1))] = i

    # Rings in file order -> one per barcode, ordered by barcode index;
    # rings of cells with no barcode are dropped, and if a cell id appears
    # twice the later ring wins.
    ring_bc = np.array([cellid_to_idx.get(c, -1) for c in cell_ids.tolist()], dtype=np.int64)
    lengths_all = np.diff(ring_offsets)
    last = {}
    for r, bi in enumerate(ring_bc.tolist()):
        if bi >= 0 and lengths_all[r] > 0:
            last[bi] = r
    order = np.array(sorted(last), dtype=np.int32)
    sel = np.array([last[i] for i in order.tolist()], dtype=np.int64)
    del last
    lengths = lengths_all[sel]
    offsets = np.zeros(len(sel) + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    # Gather the selected rings' vertices: position j of ring k comes from
    # ring_offsets[sel[k]] + j.
    src = np.arange(int(offsets[-1]), dtype=np.int64)
    src += np.repeat(ring_offsets[sel] - offsets[:-1], lengths)
    x = ring_x[src]
    y = ring_y[src]
    del src, ring_x, ring_y

    pxl_col = np.full(n_barcodes, np.nan)
    pxl_row = np.full(n_barcodes, np.nan)
    found = np.zeros(n_barcodes, dtype=bool)
    if len(order):
        cx, cy = _ragged_polygon_centroids(x, y, offsets)
        pxl_col[order] = cx
        pxl_row[order] = cy
        found[order] = True

    boundaries = CellBoundaries(barcode_index=order, offsets=offsets, x=x, y=y)
    return pxl_col, pxl_row, found, boundaries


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


def get_cellseg_projection(cloupe_obj, include_boundaries=False):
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

    Returns dict with keys: pxl_col, pxl_row, bin_size_px, microns_per_pixel,
    and boundaries (a CellBoundaries if include_boundaries and the file has
    GeoJSON polygons, else None).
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
    boundaries = None

    geojson_field = cs.get("GeoJSON")
    if geojson_field is not None:
        pxl_col, pxl_row, found, boundaries = _cellseg_positions_from_geojson(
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
        "boundaries": boundaries if include_boundaries else None,
    }


def get_spatial_projection(cloupe_obj, include_boundaries=False):
    """Return spatial coordinate arrays and scale metadata.

    Tries the Visium HD 'Spatial' projection (binned mode) first, then falls
    back to CellSegs coordinates (cell-segmentation mode).

    Returns dict with keys: pxl_col, pxl_row, bin_size_px, microns_per_pixel,
    boundaries (cell-segmentation polygons when include_boundaries is set,
    else None -- binned files have none), or None if no spatial information
    is found. All lists are aligned to the barcode order in
    cloupe_obj.matrices[0].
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
            "boundaries": None,
        }

    return get_cellseg_projection(cloupe_obj, include_boundaries=include_boundaries)


def _spot_diam_from_spatial(spatial):
    """Effective bin size in native pixels, reported as
    spot_diameter_fullres. bin_size_px (binned-mode files; the spot diameter
    for 55 um files) is preferred; a nominal 10um-equivalent cell diameter
    (derived from microns_per_pixel) is the cell-segmentation-mode fallback,
    since those files have no fixed grid; 1.0 is the last-resort fallback
    when neither is available (no Spatial projection and no CellSegs
    coordinates). Not used for the image resolution (see _mpp_from_index()).
    """
    mpp = spatial["microns_per_pixel"] if spatial else None
    bin_px = spatial["bin_size_px"] if spatial else None
    if bin_px is not None:
        return bin_px
    elif mpp:
        return 10.0 / mpp
    return 1.0


def _spot_diam_from_index(cloupe_obj):
    """Same value as _spot_diam_from_spatial(get_spatial_projection(cl)),
    from index metadata alone: for cell-segmentation files it needs only
    MicronsPerPixel, not the per-cell positions, so it skips parsing every
    cell polygon (several seconds on a ~150k-cell file)."""
    projections = getattr(cloupe_obj, "projections", None) or []
    spatial = next((p for p in projections if p["name"] == "Spatial"), None)
    if spatial is not None:
        mpp = next((p.get("MicronsPerPixel") for p in cloupe_obj.index_block.get("Projections", [])
                    if p.get("Name") == "Spatial"), None)
        coords = spatial["coordinates"]
        return _spot_diam_from_spatial({
            "bin_size_px": coords[2][0] if len(coords) > 2 else None,
            "microns_per_pixel": mpp,
        })
    cell_segs = cloupe_obj.index_block.get("CellSegs") or []
    mpp = cell_segs[0].get("MicronsPerPixel") if cell_segs else None
    return _spot_diam_from_spatial(
        {"bin_size_px": None, "microns_per_pixel": mpp} if mpp else None
    )


def _mpp_from_index(cloupe_obj):
    """The native tissue image's microns per pixel, from index metadata
    alone: the Spatial projection's MicronsPerPixel (binned and 55 um spot
    files), else the cell segmentation's (cell-segmentation files). None if
    the file records neither (no spatial data)."""
    for p in cloupe_obj.index_block.get("Projections", []):
        if p.get("Name") == "Spatial" and p.get("MicronsPerPixel"):
            return float(p["MicronsPerPixel"])
    cell_segs = cloupe_obj.index_block.get("CellSegs") or []
    mpp = cell_segs[0].get("MicronsPerPixel") if cell_segs else None
    return float(mpp) if mpp else None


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


_HD_BIN_SIZE_RE = re.compile(r"^s_(\d+)um_\d+_\d+-\d+$")


def _bin_size_um(barcodes, mpp, bin_px):
    """Bin size in microns. Visium HD bin barcodes state it exactly
    ("s_008um_..." -> 8.0, what Space Ranger's scalefactors_json.json
    records); otherwise microns_per_pixel x bin pixels, which carries
    floating-point round-off (7.999999999999999 for 8 um)."""
    m = _HD_BIN_SIZE_RE.match(barcodes[0]) if len(barcodes) else None
    if m:
        return float(int(m.group(1)))
    return (mpp * bin_px) if (mpp and bin_px) else None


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
# Data layout
# ---------------------------------------------------------------------------

_SPOT_BARCODE_RE = re.compile(r"^[ACGTN]{16}-\d+$")


def detect_layout(cloupe_obj):
    """Classify a .cloupe file's spatial data layout from cheap metadata.

    Returns (layout, details), layout one of:
      "visium_hd_bins"   Visium HD binned (barcodes s_NNNum_RRRRR_CCCCC-1)
      "visium_hd_cells"  Visium HD cell segmentation (CellSegs present)
      "visium_spots"     standard 55 um Visium (v1/CytAssist; 16-mer barcodes)
      "multi_library"    several libraries in one file (barcode suffixes
                         -1, -2, ...): the spaceranger aggr layout
      "non_spatial"      no Spatial projection and no CellSegs
      "unknown"          spatial, but none of the above
    details: n_libraries (distinct barcode suffixes) and barcode-style counts.
    """
    barcodes = cloupe_obj.matrices[0].get("Barcodes", []) if cloupe_obj.matrices else []
    suffixes = {bc.rsplit("-", 1)[-1] for bc in barcodes if "-" in bc}
    sample = barcodes[:2000]
    hd = sum(1 for bc in sample if _HD_BARCODE_RE.match(bc))
    spot = sum(1 for bc in sample if _SPOT_BARCODE_RE.match(bc))
    has_spatial_proj = any(p.get("Name") == "Spatial" for p in cloupe_obj.index_block.get("Projections", []))
    has_cellsegs = bool(cloupe_obj.index_block.get("CellSegs"))
    details = {"n_libraries": len(suffixes), "hd_barcodes": hd, "spot_barcodes": spot,
               "sampled": len(sample)}
    if len(suffixes) > 1:
        return "multi_library", details
    if has_cellsegs and not has_spatial_proj:
        return "visium_hd_cells", details
    if has_spatial_proj and sample and hd == len(sample):
        return "visium_hd_bins", details
    if has_spatial_proj and sample and spot == len(sample):
        return "visium_spots", details
    if not has_spatial_proj and not has_cellsegs:
        return "non_spatial", details
    return "unknown", details


_LAYOUT_REFUSALS = {
    "multi_library": (
        "{name} holds {n_libraries} libraries in one file (barcode suffixes -1, -2, ...): "
        "the spaceranger aggr layout. cloupe_extract reads one image and one spatial frame, "
        "so it would place every library's spots in the first library's tissue image. Not "
        "supported yet (see improvements/aggr-support.md in the Loupe2Py repository). "
        "spaceranger aggr itself does not support Visium HD."
    ),
    # Only for 55 um files on a slide type without a grid table (see spot_grids()).
    "visium_spots": (
        "{name} is standard 55 um Visium (spot barcodes), but its barcodes are not on a "
        "slide type cloupe_extract has a grid table for ({known}). Its spots' grid indices "
        "(array_row/array_col) cannot be recovered: standard Visium barcodes do not encode "
        "them. Everything else would read correctly; pass layout_check=False to read it "
        "anyway, with array_row/array_col left unset (0). To add the slide type, see "
        "improvements/standard-visium-55um.md in the Loupe2Py repository."
    ),
}


# ---------------------------------------------------------------------------
# 55 um Visium spot grids
# ---------------------------------------------------------------------------
# Standard Visium barcodes (16-mers) carry no grid position, but each slide
# type has one fixed barcode -> (array_row, array_col) layout, the same on every
# slide of that type (all 4,992 spots agree between two public samples of each
# type; types share no barcode). The tables in data/ list every spot of each
# type, built from one public Space Ranger tissue_positions file per type
# (tools/build_spot_grids.py; provenance in data/visium_spot_grids.json).

_SPOT_GRID_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


@functools.lru_cache(maxsize=1)
def spot_grids():
    """{slide type: {"meta": provenance dict, "grid": {barcode16: (row, col)}}}."""
    with open(os.path.join(_SPOT_GRID_DIR, "visium_spot_grids.json")) as f:
        meta = json.load(f)
    out = {}
    for slide, m in meta.items():
        grid = {}
        with gzip.open(os.path.join(_SPOT_GRID_DIR, m["file"]), "rt") as f:
            next(f)
            for line in f:
                b, r, c = line.rstrip("\n").split("\t")
                grid[b] = (int(r), int(c))
        out[slide] = {"meta": m, "grid": grid}
    return out


def identify_spot_slide(barcodes):
    """The slide type whose grid table holds every barcode (its 16-mer, the part
    before "-"), or None. A file is assigned a slide type only if all of its
    barcodes are on it -- never by majority."""
    keys = [bc.split("-", 1)[0] for bc in barcodes]
    for slide, g in spot_grids().items():
        if keys and all(k in g["grid"] for k in keys):
            return slide
    return None


def spot_grid_positions(barcodes, slide):
    """(array_row, array_col) int32 arrays for spot barcodes on `slide`."""
    grid = spot_grids()[slide]["grid"]
    rc = np.array([grid[bc.split("-", 1)[0]] for bc in barcodes], dtype=np.int32).reshape(-1, 2)
    return rc[:, 0].copy(), rc[:, 1].copy()


# ---------------------------------------------------------------------------
# Clusterings
# ---------------------------------------------------------------------------

def read_clustering_labels(cloupe_obj):
    """Space Ranger clusterings as {name: Labels}, in file order.

    Codes index each clustering's own `groups` list (so categories stay in
    the file's order: "Cluster 1", "Cluster 2", ..., "Cluster 10"). Any key
    outside that list -- -1 in practice -- is missing (code -1). These are
    exactly the barcodes Space Ranger excluded from secondary analysis: on
    the public CRC sample all 517 of them are unassigned in all 10
    clusterings, and they are the same 517 barcodes absent from the official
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
            raw = cloupe_obj.read_block(assign_info["Start"], assign_info["End"])
            keys = np.frombuffer(raw, dtype="<i2", count=assign_info["ArraySize"])
            meta = cloupe_obj.read_block(
                cl["Metadata"]["Start"], cl["Metadata"]["End"], as_json=True
            )
            result[name] = Labels.from_keys(keys, meta.get("groups", []))
        except Exception as exc:
            print(f"[cloupe] Warning: could not read clustering '{name}': {exc}",
                  flush=True)
    return result


def read_clusterings(cloupe_obj):
    """Space Ranger clusterings as {name: list of str labels, None where
    unassigned}. See read_clustering_labels() for the codes form."""
    return {name: labels.values()
            for name, labels in read_clustering_labels(cloupe_obj).items()}


def read_celltrack_labels(cloupe_obj):
    """User-created Loupe Browser cell tracks (annotations) as {name: Labels}.

    Loupe Browser saves these in a second index block appended after the
    pipeline's own data (the vendored parser's `next_index_block`). They are
    decoded here from the raw int16 group keys against each track's own
    `groups` list, rather than taken from the vendored parser's
    pre-converted strings, so that a missing label is a real missing value
    (code -1) instead of the string "UNASSIGNED", which a user could also
    have typed as a group name. Every label string is kept exactly as
    stored -- this is the data users most often need to carry out of Loupe
    Browser intact (commas, leading zeros, quotes, unicode included).
    """
    result = {}
    nib = getattr(cloupe_obj, "next_index_block", None) or {}
    for ct in nib.get("CellTracks", []) or []:
        name = ct.get("Name", "CellTrack")
        try:
            meta = cloupe_obj.read_block(
                ct["Metadata"]["Start"], ct["Metadata"]["End"], as_json=True
            )
            raw = cloupe_obj.read_block(ct["Values"]["Start"], ct["Values"]["End"])
            keys = np.frombuffer(raw, dtype="<i2", count=ct["Values"]["ArraySize"])
            if name in result:
                print(f"[cloupe] Warning: duplicate cell track name '{name}'; "
                      "keeping the later one", flush=True)
            result[name] = Labels.from_keys(keys, meta.get("groups", []))
        except Exception as exc:
            print(f"[cloupe] Warning: could not read cell track '{name}': {exc}",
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
        # Names can repeat (Space Ranger 2.1.0 antibody files carry two
        # "antibody_capture_2-d" projections); keep both.
        name, k = p["name"], 2
        while name in result:
            name, k = f"{p['name']}_{k}", k + 1
        result[name] = coords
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

_SYNTHETIC_PREFIXES = ("type_sum_", "genome_sum_", "normalized_sum_")


def read_feature_types(cloupe_obj):
    """Per-feature type labels from the matrix's own FeatureTypeOffsets
    table, or None if the file has none.

    The table is JSON, e.g. {"labels": ["Gene Expression", "Antibody
    Capture", "Sum", "Genome Sum", "Normalized Sum"], "offsets": [0, 18085,
    18120, 18122, 18123], "indices": null}: label k covers features
    offsets[k] .. offsets[k+1]-1 of the order given by FeatureTypeIndices
    (the identity in every file seen). The categories whose label ends in
    "Sum" are the synthetic per-file total rows (see
    exclude_synthetic_totals()).
    """
    m = (cloupe_obj.index_block.get("Matrices") or [{}])[0]
    off = m.get("FeatureTypeOffsets")
    n = m.get("FeatureCount")
    if not isinstance(off, dict) or "Start" not in off or not n:
        return None
    try:
        table = json.loads(cloupe_obj.read_block(off["Start"], off["End"]))
        labels, offsets = table["labels"], list(table["offsets"])
    except Exception:
        return None
    perm = table.get("indices")
    idx = m.get("FeatureTypeIndices")
    if perm is None and isinstance(idx, dict) and "Start" in idx:
        perm = np.frombuffer(cloupe_obj.read_block(idx["Start"], idx["End"]),
                             dtype="<u8", count=idx["ArraySize"])
    perm = np.arange(n) if perm is None else np.asarray(perm, dtype=np.int64)
    types = [None] * n
    bounds = offsets + [n]
    for k, label in enumerate(labels):
        for j in perm[bounds[k]:bounds[k + 1]].tolist():
            types[j] = label
    return types


def exclude_synthetic_totals(feature_ids, feature_names, csr, synthetic_ids=None):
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

    Space Ranger 2.1.0 files with antibody capture add a third kind,
    "normalized_sum_TRUE"/"normalized_sum_FALSE". The authoritative list is
    the matrix's own feature-type table (read_feature_types(): the
    categories ending in "Sum"); read_cloupe() passes those IDs as
    synthetic_ids. The name prefixes are a fallback for files without it.

    Returns (feature_ids, feature_names, csr, excluded_ids) -- all three
    inputs filtered (or returned as-is, with excluded_ids == [], when there
    is nothing to drop).
    """
    synthetic_ids = set(synthetic_ids or ())
    real_mask = np.array([
        not (fid.startswith(_SYNTHETIC_PREFIXES) or fid in synthetic_ids)
        for fid in feature_ids
    ], dtype=bool)
    if real_mask.all():
        return feature_ids, feature_names, csr, []

    excluded = [fid for fid, keep in zip(feature_ids, real_mask) if not keep]
    feature_ids = [fid for fid, keep in zip(feature_ids, real_mask) if keep]
    feature_names = [fn for fn, keep in zip(feature_names, real_mask) if keep]

    n_keep = int(real_mask.sum())
    if scipy.sparse.isspmatrix_csr(csr) and real_mask[:n_keep].all():
        # The usual layout: the synthetic rows are a contiguous suffix. Drop
        # them as zero-copy views of the CSR arrays instead of boolean row
        # indexing, which would copy a matrix of hundreds of millions of
        # entries just to remove its last couple of rows.
        end = int(csr.indptr[n_keep])
        kept = scipy.sparse.csr_matrix(
            (csr.data[:end], csr.indices[:end], csr.indptr[:n_keep + 1]),
            shape=(n_keep, csr.shape[1]),
        )
        return feature_ids, feature_names, kept, excluded
    return feature_ids, feature_names, csr[real_mask, :], excluded


# ---------------------------------------------------------------------------
# Progress reporting and run-time estimate
# ---------------------------------------------------------------------------

# Empirical cost model for read_cloupe(), calibrated on an Apple M1 Pro
# laptop against the two public validation files (see _estimate_seconds()).
# Deliberately coarse: it exists to replace the old "(may take several
# minutes)" message, which a JBT reviewer rightly called uninformative.
_SEC_PER_NONZERO = 4.5e-8
_SEC_PER_BARCODE = 2.0e-6
_SEC_PER_IMAGE_TILE = 8.5e-3
_SEC_PER_SEGMENTED_CELL = 3.0e-5
_SEC_FIXED = 1.0


def _estimate_seconds(nnz, n_barcodes, n_image_tiles, n_cells=0):
    """Rough wall-clock estimate for read_cloupe() from cheap index-block
    metadata: the count matrix's nonzero entries, the barcode count, the
    number of image tiles that will be decoded, and (cell-segmentation
    files) the number of cell polygons to parse."""
    return (_SEC_FIXED + _SEC_PER_NONZERO * nnz + _SEC_PER_BARCODE * n_barcodes
            + _SEC_PER_IMAGE_TILE * n_image_tiles + _SEC_PER_SEGMENTED_CELL * n_cells)


# Peak-memory model for read_cloupe(), same inputs as _estimate_seconds().
# The count matrix dominates: the int32 CSC result is 8 bytes per nonzero
# (streamed; see _matrix.py), and the front ends add their own copy on top
# (extra_bytes_per_nonzero). Per barcode: its name, positions, embeddings
# and labels. Per segmented cell: the GeoJSON text and parse buffers
# (transient) plus the polygon vertices kept. Image: decoded tiles. Fixed:
# interpreter, libraries and chunk buffers. Coarse by design, like the time
# estimate; it exists so that a file too big for the machine is flagged up
# front instead of silently swapping for an hour.
_BYTES_PER_NONZERO = 8
_BYTES_PER_BARCODE = 300
_BYTES_PER_SEGMENTED_CELL = 2000
_BYTES_PER_IMAGE_TILE = 512 * 512 * 4
_BYTES_FIXED = 1.2e9


def _estimate_peak_bytes(nnz, n_barcodes, n_image_tiles, n_cells=0, extra_bytes_per_nonzero=0,
                         extra_bytes_per_cell=0):
    return (_BYTES_FIXED + (_BYTES_PER_NONZERO + extra_bytes_per_nonzero) * nnz
            + _BYTES_PER_BARCODE * n_barcodes + _BYTES_PER_IMAGE_TILE * n_image_tiles
            + (_BYTES_PER_SEGMENTED_CELL + extra_bytes_per_cell) * n_cells)


def _physical_memory_bytes():
    """Installed RAM, or None where the platform doesn't say (Windows)."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, ValueError, OSError):
        return None


def _fmt_gb(nbytes):
    gb = nbytes / 1e9
    return f"{gb:.1f} GB" if gb < 10 else f"{gb:.0f} GB"


def _fmt_duration(sec):
    if sec < 90:
        return f"{max(1, round(sec))} s"
    return f"{sec / 60:.1f} min"


class _Progress:
    """Prints "[cloupe] <step> ... done (1.2 s)" lines when verbose."""

    def __init__(self, verbose):
        self.verbose = verbose
        self.t0 = time.perf_counter()
        self._step_t = None

    def say(self, msg):
        if self.verbose:
            print(f"[cloupe] {msg}", flush=True)

    def start(self, step):
        self._step_t = time.perf_counter()
        if self.verbose:
            print(f"[cloupe] {step} ...", end="", flush=True)

    def done(self, extra=""):
        if self.verbose:
            dt = time.perf_counter() - self._step_t
            print(f" done ({dt:.1f} s){extra}", flush=True)

    def total(self):
        return time.perf_counter() - self.t0


def _count_image_tiles(cloupe_obj, img_dims, mpp, include_image, um_per_px):
    """How many tiles stitch_tiles() would decode for this request."""
    if not include_image:
        return 0
    tile_sets = cloupe_obj.index_block.get("SpatialImageTiles", [])
    if not tile_sets or not tile_sets[0].get("Tiles") or not img_dims:
        return 0
    tiles = tile_sets[0]["Tiles"]
    levels = sorted({int(k.split("/")[0]) for k in tiles})
    target = target_image_size(img_dims, mpp, um_per_px)
    src_level, _, _, _ = _select_pyramid_level(
        img_dims[0], img_dims[1], levels, target_size=target
    )
    return sum(1 for k in tiles if k.startswith(f"{src_level}/"))


# ---------------------------------------------------------------------------
# Main entry point: read a .cloupe file into memory
# ---------------------------------------------------------------------------

def _format_error(cloupe_path, fmt_info, hint):
    err = UnvalidatedFormatVersionError(
        f"{os.path.basename(cloupe_path)} reports .cloupe format version(s) "
        "that have not been validated against real paired SpaceRanger "
        "output:\n" + "\n".join(f"  - {w}" for w in fmt_info["warnings"]) +
        "\nThe parser may still be correct -- it just hasn't been checked "
        "for this specific version combination. Pass version_check=False "
        "to proceed anyway; you are then responsible for independently "
        "verifying the result before trusting it." + hint
    )
    err.format_info = fmt_info
    return err


def read_cloupe(cloupe_path, include_image=True, version_check=True, um_per_px=2.0,
                include_boundaries=False, layout_check=True, verbose=True,
                extra_bytes_per_nonzero=0, extra_bytes_per_cell=0):
    """Read everything this package extracts from a .cloupe file, in memory.

    This is the path both downstream packages use (loupe2py builds an
    AnnData from the result directly; Loupe2R reaches it through
    reticulate). Nothing is written to disk. extract_cloupe() is the same
    read followed by writing the result out as files.

    Parameters
    ----------
    cloupe_path : str
    include_image : bool
        Stitch and return the tissue image (CloupeData.image).
    version_check : bool
        If True (default), raise UnvalidatedFormatVersionError before
        reading any data when the file's internal format version(s) fall
        outside _TESTED_VERSIONS. The exception carries the detected
        versions as `.format_info`. Pass False to proceed anyway (a warning
        is printed and recorded in CloupeData.format_info); you are then
        responsible for independently verifying the result.
    um_per_px : float or None
        Tissue-image resolution in microns per pixel; see extract_cloupe().
        Default 2.0. None means full native resolution.
    layout_check : bool
        If True (default), raise UnsupportedLayoutError for data layouts not
        handled correctly yet (see detect_layout()): several libraries in
        one file (spaceranger aggr), and standard 55 um Visium spots. False
        reads them anyway -- for validation work; the error message says
        what would be wrong.
    include_boundaries : bool
        Also return the cell-segmentation polygons (CloupeData.
        cell_boundaries) -- the exact cell outlines, not just their
        centroids. Only cell-segmentation files have them; ignored (None)
        for binned files. Costs memory (~3M vertices for ~150k cells), no
        extra parsing time: the same GeoJSON is parsed for the centroids.
    verbose : bool
        Print an up-front time and memory estimate and per-step progress.
        A warning that the estimated memory exceeds 75% of the machine's
        RAM is printed either way.
    extra_bytes_per_nonzero : int
        For front ends: bytes per count-matrix nonzero their own
        conversion adds at its peak, so the memory estimate covers the
        whole import (loupe2py's layers["counts"] copy: 8; Loupe2R's
        dgCMatrix, double values: 8).
    extra_bytes_per_cell : int
        Likewise, per segmented cell (cell-segmentation files only): what
        the front end's own polygon objects cost at their peak (Loupe2R,
        with segmentations: 6000, measured on the 1.3M-cell 11 mm file).

    Returns
    -------
    CloupeData (see cloupe_extract.model)
    """
    if um_per_px is not None and um_per_px <= 0:
        raise ValueError(
            f"um_per_px must be > 0 (or None for native resolution), got {um_per_px}"
        )
    prog = _Progress(verbose)
    name = os.path.basename(cloupe_path)

    # Cheap first pass (index metadata, projections; no count matrix): check
    # format versions before reading anything heavy, and size the job.
    light = Cloupe(cloupe_path, load_csr=False)
    fmt_info = check_format_version(light)
    fmt_info["provenance"] = read_provenance(light)
    for w in fmt_info["warnings"]:
        print(f"[cloupe] WARNING: {w}", flush=True)
    if fmt_info["warnings"] and version_check:
        raise _format_error(cloupe_path, fmt_info, "")

    layout, layout_details = detect_layout(light)
    fmt_info["layout"] = layout
    spot_slide = None
    if layout == "visium_spots":
        spot_slide = identify_spot_slide(light.matrices[0]["Barcodes"])
        if spot_slide is not None:
            m = spot_grids()[spot_slide]["meta"]
            fmt_info["spot_slide"] = {"type": spot_slide, "chemistry": m["chemistry_description"],
                                      "grid_source": m["source_dataset"]}
    if layout in _LAYOUT_REFUSALS and not (layout == "visium_spots" and spot_slide):
        known = ", ".join(f"{k}: {g['meta']['chemistry_description']}" for k, g in spot_grids().items())
        msg = _LAYOUT_REFUSALS[layout].format(name=name, known=known, **layout_details)
        if layout_check:
            raise UnsupportedLayoutError(msg)
        print(f"[cloupe] WARNING (layout_check=False): {msg}", flush=True)
    channels = image_channels(light)
    fmt_info["image_channels"] = [{k: c[k] for k in ("name", "color", "type")} for c in channels]

    mtx_meta = light.index_block["Matrices"][0]
    nnz = int(mtx_meta["CSRValues"]["ArraySize"])
    n_barcodes = int(mtx_meta["BarcodeCount"])
    spot_diam = _spot_diam_from_index(light)
    native_mpp = _mpp_from_index(light)
    img_dims = None
    for ts in light.index_block.get("SpatialImageTiles", []):
        img_dims = ts.get("Dims")
        break
    if include_image and img_dims and um_per_px is not None and not native_mpp:
        print(f"[cloupe] WARNING: {name} records no microns per pixel; the tissue image "
              "is read at native resolution.", flush=True)
    n_tiles = _count_image_tiles(light, img_dims, native_mpp, include_image, um_per_px)
    if is_multichannel_fluorescence(channels):
        n_tiles *= len(channels)
    is_cellseg = (not any(p["name"] == "Spatial" for p in light.projections)
                  and bool(light.index_block.get("CellSegs")))
    n_cells = n_barcodes if is_cellseg else 0
    est = _estimate_seconds(nnz, n_barcodes, n_tiles, n_cells=n_cells)
    mem = _estimate_peak_bytes(nnz, n_barcodes, n_tiles, n_cells=n_cells,
                               extra_bytes_per_nonzero=extra_bytes_per_nonzero,
                               extra_bytes_per_cell=extra_bytes_per_cell)
    prog.say(f"Reading {name}: {nnz:,} nonzero counts, {n_barcodes:,} barcodes"
             + (f", {n_tiles:,} image tiles" if n_tiles else "")
             + f" (estimated {_fmt_duration(est * 0.5)}-{_fmt_duration(est * 2)}"
             f" and ~{_fmt_gb(mem)} of memory on a laptop)")
    ram = _physical_memory_bytes()
    if ram and mem > 0.75 * ram:
        # Always shown, even when not verbose: past this point the time
        # estimate means nothing (the 11 mm sample took 46 min instead of
        # ~1 under memory pressure).
        print(f"[cloupe] WARNING: this needs about {_fmt_gb(mem)} of memory and this "
              f"machine has {_fmt_gb(ram)} of RAM. Expect swapping and a much slower "
              "read than estimated; close other programs or use a machine with more "
              "memory.", flush=True)

    # Count matrix, streamed from its compressed blocks straight into CSC
    # (see _matrix.py): peak memory is about the result's own size, and the
    # synthetic total rows are dropped as it is read.
    prog.start("Reading count matrix")
    cl = light
    matrix = cl.matrices[0]
    barcodes = list(matrix["Barcodes"])
    feature_ids = list(matrix["FeatureIds"])
    feature_names = list(matrix["FeatureNames"])
    n_features = matrix["FeatureCount"]

    # Structural sanity checks: catch a mis-parsed file (wrong offsets from
    # an unexpected format revision) as an immediate, specific error rather
    # than a downstream object that looks fine until someone notices the
    # biology is wrong.
    assert len(feature_ids) == n_features, \
        f"FeatureCount ({n_features}) != len(FeatureIds) ({len(feature_ids)})"
    assert len(feature_names) == n_features, \
        f"FeatureCount ({n_features}) != len(FeatureNames) ({len(feature_names)})"
    assert len(barcodes) == n_barcodes, \
        f"BarcodeCount ({n_barcodes}) != len(Barcodes) ({len(barcodes)})"

    all_types = read_feature_types(light)
    if all_types is None or len(all_types) != len(feature_ids):
        all_types = ["Gene Expression"] * len(feature_ids)
    synthetic = {fid for fid, t in zip(feature_ids, all_types)
                 if isinstance(t, str) and t.endswith("Sum")}
    keep = np.array([not (fid.startswith(_SYNTHETIC_PREFIXES) or fid in synthetic)
                     for fid in feature_ids], dtype=bool)
    excluded = [fid for fid, k in zip(feature_ids, keep) if not k]
    feature_types = [t for t, k in zip(all_types, keep) if k]
    feature_ids = [fid for fid, k in zip(feature_ids, keep) if k]
    feature_names = [fn for fn, k in zip(feature_names, keep) if k]
    # Values are stored as float64 but are integral UMI counts; they are
    # converted to int32 chunk by chunk, refusing rather than truncating if
    # that ever stops being true. Explicit zeros (none seen in real files)
    # are dropped, so nonzeros per barcode = features detected.
    counts, _ = read_counts_csc(cl.cloupe_path, matrix, keep_rows=keep, name=name)
    prog.done(f": {len(feature_ids):,} features x {n_barcodes:,} barcodes")
    if excluded:
        prog.say(f"Excluded {len(excluded)} synthetic total row(s): {excluded}")

    # Positions (for cell-segmentation files: the true area centroid of
    # every cell polygon -- the slow part of those files).
    prog.start("Reading spatial positions")
    spatial = get_spatial_projection(cl, include_boundaries=include_boundaries)
    has_spatial = spatial is not None
    cell_boundaries = spatial.get("boundaries") if spatial else None
    if has_spatial:
        pxl_col = np.array(spatial["pxl_col"], dtype=np.float64)
        pxl_row = np.array(spatial["pxl_row"], dtype=np.float64)
        assert len(pxl_col) == n_barcodes and len(pxl_row) == n_barcodes, \
            "Spatial projection coordinate count does not match BarcodeCount"
    else:
        pxl_col = np.full(n_barcodes, np.nan)
        pxl_row = np.full(n_barcodes, np.nan)
    mpp = spatial["microns_per_pixel"] if spatial else None
    bin_px = spatial["bin_size_px"] if spatial else None
    # Pixel rounding is only meaningful for a square grid of known pitch
    # (never actually needed: HD barcodes encode their position). For 55 um
    # spots the third Spatial coordinate is the spot diameter, not a grid
    # pitch, and rounding gives wrong indices -- leave them unset (0).
    grid_px = bin_px if layout != "visium_spots" else None
    if spot_slide is not None:
        # 55 um spots on a known slide type: the slide's own barcode -> grid table.
        array_row, array_col = spot_grid_positions(barcodes, spot_slide)
    else:
        arr = [parse_array_position(bc, pr, pc, grid_px)
               for bc, pr, pc in zip(barcodes, pxl_row.tolist(), pxl_col.tolist())]
        array_row = np.fromiter((a[0] for a in arr), dtype=np.int32, count=n_barcodes)
        array_col = np.fromiter((a[1] for a in arr), dtype=np.int32, count=n_barcodes)
        del arr
    prog.done("" if has_spatial else ": none in this file")

    # Tissue image. Stitched (and, by default, downsampled) before the scale
    # factors below, so tissue_hires_scalef can describe the image actually
    # produced.
    image = None
    if include_image:
        prog.start("Stitching tissue image" + (
            f" ({len(channels)}-channel fluorescence composite)"
            if is_multichannel_fluorescence(channels) else ""))
        target_size = target_image_size(img_dims, native_mpp, um_per_px)
        img = stitch_image(cl, target_size=target_size)
        if img is None:
            prog.done(": no image tiles found (or Pillow unavailable)")
        else:
            image = np.asarray(img, dtype=np.uint8)
            prog.done(f": {img.size[0]}x{img.size[1]} px")
            del img

    # Scale factors (Space Ranger scalefactors_json.json convention).
    #
    # tissue_hires_scalef/tissue_lowres_scalef are both set to the SAME
    # value, computed from the actual stitched image: this package only ever
    # extracts ONE raster, registered under both keys, so both describe that
    # raster's relationship to the native full-res pixel space of
    # pxl_row/pxl_col. 1.0 when there is no image or it is native resolution.
    hires_sf = (image.shape[1] / img_dims[0]) if (image is not None and img_dims) else 1.0
    sf = {
        "tissue_hires_scalef": hires_sf,
        "tissue_lowres_scalef": hires_sf,
        "fiducial_diameter_fullres": spot_diam,
        "spot_diameter_fullres": spot_diam,
        "microns_per_pixel": mpp,
        # 55 um spots are not bins (Space Ranger writes no bin_size_um for them).
        "bin_size_um": None if layout == "visium_spots" else _bin_size_um(barcodes, mpp, bin_px),
    }
    if img_dims:
        sf["image_width_px"] = img_dims[0]
        sf["image_height_px"] = img_dims[1]

    # Embeddings, clusterings, user annotations.
    embeddings = get_embeddings(cl)
    in_secondary = in_secondary_analysis(embeddings, n_barcodes)
    n_excl = int((~in_secondary).sum())
    if n_excl:
        prog.say(f"{n_excl:,} barcode(s) were excluded from Space Ranger's secondary "
                 "analysis: NaN embeddings, no cluster labels")
    clusterings = read_clustering_labels(cl)
    celltracks = read_celltrack_labels(cl)
    if celltracks:
        prog.say(f"Found {len(celltracks)} user cell track(s): {list(celltracks)}")

    prog.say(f"Read {name} in {_fmt_duration(prog.total())}")
    return CloupeData(
        counts=counts,
        barcodes=barcodes,
        feature_ids=feature_ids,
        feature_names=feature_names,
        feature_types=feature_types,
        pxl_row=pxl_row,
        pxl_col=pxl_col,
        array_row=array_row,
        array_col=array_col,
        has_spatial=has_spatial,
        scalefactors=sf,
        image=image,
        embeddings=embeddings,
        in_secondary_analysis=in_secondary,
        clusterings=clusterings,
        celltracks=celltracks,
        format_info=fmt_info,
        excluded_features=excluded,
        cell_boundaries=cell_boundaries,
    )


# ---------------------------------------------------------------------------
# Writing the result out as files (CLI / debugging / interchange)
# ---------------------------------------------------------------------------

def _num(v):
    """Shortest exact (round-trip) text for a float, or "" for NaN/None."""
    if v is None or not np.isfinite(v):
        return ""
    return repr(float(v))


def _fmt_num(v, decimals):
    """Fixed-point number, or NA for NaN/None. Kept for compatibility; the
    writers below use _num() (full precision, empty for missing)."""
    if v is None or not np.isfinite(v):
        return "NA"
    return f"{v:.{decimals}f}"


def _write_labels_csv(path, barcodes, columns):
    """columns: {name: Labels}. Proper CSV quoting (commas, quotes and
    newlines inside labels survive); a missing label is an empty field."""
    names = list(columns)
    values = [columns[n].values() for n in names]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, quoting=csv.QUOTE_MINIMAL)
        w.writerow(["barcode"] + names)
        for i, bc in enumerate(barcodes):
            w.writerow([bc] + ["" if v[i] is None else v[i] for v in values])


def write_cloupe_data(data, outdir):
    """Write a CloupeData out as Space Ranger-convention files in outdir.

    These files are a convenience export (CLI use, interchange, debugging);
    neither loupe2py nor Loupe2R reads them back any more. Up to 0.4.0 they
    were the only path, and lossy: positions rounded to 4 decimals and
    unquoted CSV. Now: full-precision numbers, properly quoted CSV (labels
    with commas, quotes or newlines survive), and missing values as empty
    fields. Reading them back with type inference (pandas.read_csv or R's
    read.csv defaults) can still turn a label like "01" into the number 1;
    read label columns as strings, or use read_cloupe() instead.

    Files: matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz (10x layout),
    tissue_positions.csv, scalefactors_json.json, tissue_hires_image.png (if
    an image was read), projections.csv, clusterings.csv, celltracks.csv,
    cell_boundaries.csv.gz (each only if non-empty), format_info.json.
    """
    os.makedirs(outdir, exist_ok=True)

    # gzip level 1: these are large, and level 9 (Python's default) took
    # minutes on a 217M-nonzero matrix for a few percent smaller output.
    with gzip.open(os.path.join(outdir, "matrix.mtx.gz"), "wb", compresslevel=1) as f:
        scipy.io.mmwrite(f, data.counts)
    with gzip.open(os.path.join(outdir, "barcodes.tsv.gz"), "wt", compresslevel=1) as f:
        f.write("\n".join(data.barcodes) + "\n")
    with gzip.open(os.path.join(outdir, "features.tsv.gz"), "wt", compresslevel=1) as f:
        for fid, fname, ftype in zip(data.feature_ids, data.feature_names, data.feature_types):
            f.write(f"{fid}\t{fname}\t{ftype}\n")

    with open(os.path.join(outdir, "tissue_positions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["barcode", "in_tissue", "array_row", "array_col",
                    "pxl_row_in_fullres", "pxl_col_in_fullres"])
        for bc, ar, ac, pr, pc in zip(data.barcodes, data.array_row.tolist(),
                                      data.array_col.tolist(), data.pxl_row.tolist(),
                                      data.pxl_col.tolist()):
            w.writerow([bc, 1, ar, ac, _num(pr), _num(pc)])

    with open(os.path.join(outdir, "scalefactors_json.json"), "w") as f:
        json.dump(data.scalefactors, f, indent=2)

    if data.image is not None and _HAS_PILLOW:
        Image.fromarray(data.image, "RGB").save(os.path.join(outdir, "tissue_hires_image.png"))

    if data.embeddings:
        with open(os.path.join(outdir, "projections.csv"), "w", newline="") as f:
            w = csv.writer(f)
            header = ["barcode"]
            for pname, coords in data.embeddings.items():
                header += [f"{pname}_{d + 1}" for d in range(coords.shape[1])]
            w.writerow(header)
            stacked = np.column_stack(list(data.embeddings.values()))
            for bc, row in zip(data.barcodes, stacked.tolist()):
                w.writerow([bc] + [_num(v) for v in row])

    if data.clusterings:
        _write_labels_csv(os.path.join(outdir, "clusterings.csv"), data.barcodes,
                          data.clusterings)
    if data.celltracks:
        _write_labels_csv(os.path.join(outdir, "celltracks.csv"), data.barcodes,
                          data.celltracks)

    if data.cell_boundaries is not None:
        # Long format, one row per vertex (the layout Seurat's
        # CreateSegmentation() and most GIS tools read): barcode, x, y.
        b = data.cell_boundaries
        with gzip.open(os.path.join(outdir, "cell_boundaries.csv.gz"), "wt",
                       compresslevel=1, newline="") as f:
            w = csv.writer(f)
            w.writerow(["barcode", "x", "y"])
            for k, bi in enumerate(b.barcode_index.tolist()):
                bc = data.barcodes[bi]
                lo, hi = int(b.offsets[k]), int(b.offsets[k + 1])
                for xv, yv in zip(b.x[lo:hi].tolist(), b.y[lo:hi].tolist()):
                    w.writerow([bc, repr(xv), repr(yv)])

    with open(os.path.join(outdir, "format_info.json"), "w") as f:
        json.dump(data.format_info, f, indent=2)
    return outdir


def extract_cloupe(cloupe_path, outdir, include_image=True, version_check=True, um_per_px=2.0):
    """Extract everything from a .cloupe file into outdir as files.

    Equivalent to write_cloupe_data(read_cloupe(...), outdir). For use from
    Python or R, prefer read_cloupe(): it returns the same data in memory,
    exactly, without the file round trip.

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
        before any data is extracted. format_info.json (the detected
        versions) is still written to outdir first. Pass False to proceed
        anyway: a warning is still printed and recorded in
        format_info.json, but extraction continues -- the caller is then
        responsible for independently verifying the result.
    um_per_px : float or None
        Target tissue-image resolution in microns per pixel, the same for
        every data layout (Visium HD bins and cells, 55 um spots); one
        uniform resize of the whole native image. Default 2.0: safely under
        both known crash thresholds (Pillow's decompression-bomb guard on
        reload; R's double-precision memory expansion) even on
        multi-billion-pixel capture areas. Space Ranger's
        tissue_hires_image.png is capped in pixels (6000 px on the long side
        for Visium HD, 2000 for standard Visium), so its resolution varies
        with the image: 0.5-5.7 um/px on the public samples checked, coarser
        than 2 um/px on every 55 um sample and large HD captures, finer on
        small HD captures.
        Pass None for full native resolution, no resize -- real crash risk
        on large capture areas, opt in deliberately. Ignored when
        include_image=False. Never exceeds native resolution (silently
        clamped).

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
        If um_per_px is not None and <= 0.
    """
    if um_per_px is not None and um_per_px <= 0:
        raise ValueError(
            f"um_per_px must be > 0 (or None for native resolution), got {um_per_px}"
        )
    os.makedirs(outdir, exist_ok=True)
    try:
        data = read_cloupe(cloupe_path, include_image=include_image,
                           version_check=version_check, um_per_px=um_per_px)
    except UnvalidatedFormatVersionError as err:
        # Provenance survives the refusal: the detected versions are on
        # record even though nothing was extracted.
        format_info_path = os.path.join(outdir, "format_info.json")
        with open(format_info_path, "w") as f:
            json.dump(err.format_info, f, indent=2)
        raise _format_error(
            cloupe_path, err.format_info,
            f" (Detected versions were written to {format_info_path}.)",
        ) from None
    write_cloupe_data(data, outdir)
    print(f"[cloupe] Done -> {outdir}", flush=True)
    return outdir


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(
            "Usage: python -m cloupe_extract.extract <cloupe_path> <outdir> "
            "[--no-version-check] [--um-per-px=<N>|native]"
        )
        sys.exit(1)
    _version_check = "--no-version-check" not in sys.argv[3:]
    _um_per_px = 2.0
    for _arg in sys.argv[3:]:
        if _arg.startswith("--um-per-px="):
            _val = _arg.split("=", 1)[1]
            _um_per_px = None if _val == "native" else float(_val)
    extract_cloupe(sys.argv[1], sys.argv[2], version_check=_version_check, um_per_px=_um_per_px)
