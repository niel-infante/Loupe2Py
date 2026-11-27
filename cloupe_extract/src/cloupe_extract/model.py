"""In-memory result of reading a .cloupe file: what read_cloupe() returns.

Framework-agnostic on purpose, like the rest of this package: only numpy,
scipy and plain Python containers, no pandas, AnnData or Seurat types.
loupe2py builds an AnnData from it directly; Loupe2R reaches the same object
through reticulate. Neither goes through intermediate text files any more.
Up to cloupe_extract 0.4.0 both round-tripped through CSV and gzip-compressed
MTX text, which cost several minutes on a large file, lost precision
(positions rounded to 4 decimals), and was fragile: labels containing
commas broke the unquoted CSV, and type inference on re-read turned "01"
into 1.

Categorical data (Space Ranger clusterings, Loupe Browser cell tracks) is
held as Labels: integer codes plus the category list, in the file's own
group order. Codes are the natural form for both front ends: pandas has
Categorical.from_codes(), and R factors are integer codes with levels.
Code -1 means "no label".
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
import scipy.sparse


@dataclass
class Labels:
    """A categorical column: codes[i] indexes into categories, -1 = missing.

    categories keeps the file's own group order (e.g. "Cluster 1",
    "Cluster 2", ..., "Cluster 10"), not a text sort, and every label is
    kept exactly as stored: "01" stays "01", "Tumor, invasive" stays one
    label.
    """

    codes: np.ndarray            # int32, length n_barcodes, -1 = missing
    categories: List[str]

    def values(self):
        """Labels as a list of str, with None where missing."""
        cats = self.categories
        return [cats[c] if c >= 0 else None for c in self.codes.tolist()]

    @classmethod
    def from_keys(cls, keys, groups):
        """Build from raw .cloupe group keys: any key outside
        [0, len(groups)) -- in practice -1 -- is missing."""
        keys = np.asarray(keys, dtype=np.int64)
        codes = np.where((keys >= 0) & (keys < len(groups)), keys, -1).astype(np.int32)
        return cls(codes=codes, categories=[str(g) for g in groups])


@dataclass
class CellBoundaries:
    """Cell-segmentation polygon boundaries, as ragged arrays.

    One exterior ring per cell, exactly as stored in the file's embedded
    GeoJSON (which is coordinate-for-coordinate the same as Space Ranger's
    own segmented_outputs/cell_segmentations.geojson): vertices of polygon
    k are (x[offsets[k]:offsets[k+1]], y[offsets[k]:offsets[k+1]]), in
    native full-resolution pixel coordinates (x = column, y = row), rings
    closed (first vertex repeated last), and it belongs to barcode
    barcode_index[k]. Polygons whose cell has no barcode in the count
    matrix (cells Space Ranger filtered out) are not included.

    This is the layout shapely.from_ragged_array() and GeoArrow use; R
    builds Seurat Segmentation objects from it directly.
    """

    barcode_index: np.ndarray    # int32, per polygon
    offsets: np.ndarray          # int64, n_polygons + 1
    x: np.ndarray                # float64, per vertex
    y: np.ndarray                # float64, per vertex

    @property
    def n_polygons(self):
        return len(self.barcode_index)


@dataclass
class CloupeData:
    """Everything read_cloupe() extracts from one .cloupe file.

    All per-barcode arrays are aligned to `barcodes`; all per-feature arrays
    to `feature_ids`.
    """

    counts: scipy.sparse.csc_matrix
    """Count matrix, features x barcodes, int32, synthetic total rows
    removed. CSC, so it is directly a features x cells dgCMatrix for Seurat,
    and counts.T is a cells x features CSR matrix for AnnData without a copy."""

    barcodes: List[str]
    feature_ids: List[str]
    feature_names: List[str]
    feature_types: List[str]

    pxl_row: np.ndarray
    """Full-resolution pixel row (y) per barcode, float64, NaN if unknown."""
    pxl_col: np.ndarray
    """Full-resolution pixel column (x) per barcode, float64, NaN if unknown."""
    array_row: np.ndarray
    """Grid row per barcode, int32. Exact for Visium HD binned barcodes
    (parsed from the barcode itself); 0 for cell-segmentation cells."""
    array_col: np.ndarray
    """Grid column per barcode, int32; see array_row."""
    has_spatial: bool
    """False if the file has no spatial coordinates at all (e.g. a
    non-spatial .cloupe). Positions are then all NaN."""

    scalefactors: dict
    """Space Ranger scalefactors_json.json-style dict (plus microns_per_pixel,
    bin_size_um, image_width_px/image_height_px when known)."""

    image: Optional[np.ndarray]
    """Stitched tissue image, uint8 (height, width, 3), or None."""

    embeddings: Dict[str, np.ndarray]
    """Non-spatial projections (e.g. "UMAP"), float64 (n_barcodes, ndim).
    NaN rows for barcodes Space Ranger excluded from secondary analysis."""

    in_secondary_analysis: np.ndarray
    """bool per barcode: False if Space Ranger excluded it from secondary
    analysis (NaN embeddings, no cluster labels)."""

    clusterings: Dict[str, Labels]
    """Space Ranger clusterings, e.g. "Graph-based", in file order."""

    celltracks: Dict[str, Labels]
    """User-created Loupe Browser cell tracks (annotations), in file order."""

    format_info: dict
    """{"versions": ..., "warnings": [...], "provenance": {...}}: the
    file's internal format versions and what it records about its origin."""

    excluded_features: List[str] = field(default_factory=list)
    """IDs of the synthetic per-file total rows that were dropped."""

    cell_boundaries: Optional[CellBoundaries] = None
    """Cell polygons (cell-segmentation files, read_cloupe(...,
    include_boundaries=True)); None otherwise."""

    @property
    def has_image(self):
        return self.image is not None

    @property
    def has_cell_boundaries(self):
        return self.cell_boundaries is not None

    @property
    def n_barcodes(self):
        return len(self.barcodes)

    @property
    def n_features(self):
        return len(self.feature_ids)
