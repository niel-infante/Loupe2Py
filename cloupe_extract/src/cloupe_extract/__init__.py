"""Shared .cloupe extraction core underlying both loupe2py (Python, AnnData)
and Loupe2R (R, Seurat, via reticulate). Framework-agnostic: read_cloupe()
parses a .cloupe file into plain numpy/scipy/Python data (CloupeData);
extract_cloupe() writes the same data out as Space Ranger-convention files.
It has no knowledge of AnnData or Seurat itself.
"""

from .extract import (
    TileReader,
    UnsupportedLayoutError,
    UnvalidatedFormatVersionError,
    detect_layout,
    estimate_image_memory,
    extract_cloupe,
    image_channels,
    read_cloupe,
    stitch_image,
    stitch_tiles,
    write_cloupe_data,
)
from .model import CellBoundaries, CloupeData, Labels

__all__ = [
    "CellBoundaries",
    "CloupeData",
    "Labels",
    "TileReader",
    "UnsupportedLayoutError",
    "UnvalidatedFormatVersionError",
    "detect_layout",
    "image_channels",
    "stitch_image",
    "estimate_image_memory",
    "extract_cloupe",
    "read_cloupe",
    "stitch_tiles",
    "write_cloupe_data",
]

__version__ = "0.4.0"
