"""Import 10x Genomics .cloupe files (including Visium HD) into squidpy-ready AnnData objects."""

from cloupe_extract import extract_cloupe, read_cloupe, UnvalidatedFormatVersionError

from .anndata_io import cloupe_to_anndata
from .spatialdata_io import cloupe_to_spatialdata

__all__ = [
    "cloupe_to_anndata",
    "cloupe_to_spatialdata",
    "extract_cloupe",
    "read_cloupe",
    "UnvalidatedFormatVersionError",
]

__version__ = "0.5.0"
