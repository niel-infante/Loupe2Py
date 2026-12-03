"""
Build a SpatialData object from a .cloupe file: cloupe_to_spatialdata().

Plain AnnData (cloupe_to_anndata()) holds one point per barcode and one
downsampled image. SpatialData (scverse) can hold what the .cloupe file
actually contains:

- shapes: the exact cell-segmentation polygons, coordinate-for-coordinate
  as Space Ranger wrote them, for cell-segmentation files; exact bin squares
  for binned files;
- images: the full-resolution tissue image as a multiscale pyramid, read
  lazily, tile by tile, from the .cloupe file's own Deep Zoom pyramid, so a
  multi-billion-pixel image costs nothing until a region of it is used;
- tables: the same AnnData cloupe_to_anndata() builds, annotating the shapes.

All elements share one coordinate system, "global": native full-resolution
pixels of the tissue image (the frame of obsm['spatial'] and of Space
Ranger's pxl_row/pxl_col_in_fullres).

spatialdata, geopandas, shapely and dask are optional dependencies:
pip install "loupe2py[spatialdata]".
"""

import os
import warnings

import numpy as np
import pandas as pd

from cloupe_extract import TileReader, image_channels, read_cloupe
from cloupe_extract._vendor.cloupe import Cloupe
from cloupe_extract.extract import is_multichannel_fluorescence

from .anndata_io import _derive_sample_name, anndata_from_cloupe_data

COORDINATE_SYSTEM = "global"


def _require_spatialdata():
    try:
        import dask.array  # noqa: F401
        import geopandas  # noqa: F401
        import shapely  # noqa: F401
        import spatialdata  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "cloupe_to_spatialdata() needs the optional SpatialData dependencies: "
            'pip install "loupe2py[spatialdata]" (spatialdata, geopandas, shapely, dask). '
            f"Original error: {exc}"
        ) from exc


# ---------------------------------------------------------------------------
# Lazy multiscale image from the .cloupe tile pyramid
# ---------------------------------------------------------------------------

def _load_tile_chw(tile_reader, level, col, row, height, width, gray=False, dtype=np.uint8):
    """One dask chunk: tile (col, row) of `level` as uint8 (3, height,
    width), or (1, height, width) with gray=True: a fluorescence channel,
    stored either as 8-bit grayscale-in-RGB tiles or as 16-bit grayscale
    tiles (kept at full depth, dtype uint16). Missing tiles (none observed,
    but the pyramid format allows gaps) are black, as in stitch_tiles()."""
    n = 1 if gray else 3
    out = np.zeros((n, height, width), dtype=dtype)
    tile = tile_reader.read_tile(level, col, row)
    if tile is not None:
        if tile.ndim == 2:
            tile = tile[..., None]
        h, w = min(height, tile.shape[0]), min(width, tile.shape[1])
        out[:, :h, :w] = tile[:h, :w, :n].transpose(2, 0, 1)
    return out


def lazy_tile_level(tile_reader, level, gray=False):
    """A dask array (c=3, y, x) -- or (c=1, y, x) with gray=True -- over
    one pyramid level, one chunk per tile, each chunk read from the
    .cloupe file only when computed."""
    import dask.array as da
    from dask.highlevelgraph import HighLevelGraph

    w, h = tile_reader.level_size(level)
    t = tile_reader.tile_size
    dtype = tile_reader.dtype if gray else np.dtype(np.uint8)
    ncol, nrow = tile_reader.level_grid(level)
    row_h = tuple(min(t, h - r * t) for r in range(nrow))
    col_w = tuple(min(t, w - c * t) for c in range(ncol))
    name = (f"cloupe-tiles-{os.path.basename(tile_reader.cloupe_path)}-L{level}"
            f"{'-gray' if gray else ''}-{id(tile_reader):x}")
    dsk = {
        (name, 0, r, c): (_load_tile_chw, tile_reader, level, c, r, row_h[r], col_w[c], gray, dtype)
        for r in range(nrow) for c in range(ncol)
    }
    graph = HighLevelGraph.from_collections(name, dsk, dependencies=())
    return da.Array(graph, name, chunks=((1 if gray else 3,), row_h, col_w), dtype=dtype)


def _unique_names(names):
    seen, out = {}, []
    for n in names:
        seen[n] = seen.get(n, 0) + 1
        out.append(n if seen[n] == 1 else f"{n}_{seen[n]}")
    return out


def lazy_multiscale_image(tile_reader, channel_readers=None, channel_names=None):
    """SpatialData multiscale image (DataTree, scale0 = native) built from
    the pyramid's own levels -- not resampled from native, so rendering a
    coarse level reads only that level's few tiles.

    For a multichannel fluorescence image pass channel_readers (one
    TileReader per channel tile set) and channel_names: the result then has
    one image channel per stain (c = channel names) instead of RGB, at the
    file's own bit depth (uint16 for 16-bit channels -- the raw intensities,
    not the scaled display composite)."""
    from spatialdata.models import Image2DModel
    from spatialdata.transformations import Identity, set_transformation
    from xarray import DataArray, Dataset, DataTree

    import dask.array as da

    levels = sorted(tile_reader.levels, reverse=True)  # native first
    if channel_readers:
        c_coords = _unique_names(channel_names)
        arrays = [da.concatenate([lazy_tile_level(r, lvl, gray=True) for r in channel_readers], axis=0)
                  for lvl in levels]
    else:
        c_coords = ["r", "g", "b"]
        arrays = [lazy_tile_level(tile_reader, lvl) for lvl in levels]
    h0, w0 = arrays[0].shape[1:]
    scales = {}
    for i, arr in enumerate(arrays):
        h, w = arr.shape[1:]
        # Pixel-centre coordinates in native (scale0) units -- spatialdata's
        # own multiscale convention, which its spatial queries (.sel) rely
        # on. spatialdata derives each level's scale from the shape ratio
        # h0/h, w0/w; Deep Zoom levels are exactly 2^k coarser but their
        # sizes are rounded up, so that ratio is fractionally under 2^k (e.g.
        # 7.9985 for 2^3). The resulting offset stays below one pixel of
        # the level concerned; coordinates use the same ratio so queries and
        # transforms agree.
        coords = {
            "c": c_coords,
            "y": (np.arange(h) + 0.5) * (h0 / h),
            "x": (np.arange(w) + 0.5) * (w0 / w),
        }
        scales[f"scale{i}"] = Dataset(
            {"image": DataArray(arr, name="image", dims=["c", "y", "x"], coords=coords)}
        )
    tree = DataTree.from_dict(scales)
    set_transformation(tree, {COORDINATE_SYSTEM: Identity()}, set_all=True)
    Image2DModel().validate(tree)
    return tree


# ---------------------------------------------------------------------------
# Shapes
# ---------------------------------------------------------------------------

def _polygons_from_ragged(x, y, offsets):
    import shapely
    coords = np.column_stack([x, y])
    n = len(offsets) - 1
    return shapely.from_ragged_array(
        shapely.GeometryType.POLYGON, coords, (offsets, np.arange(n + 1, dtype=np.int64))
    )


def cell_boundary_shapes(cell_boundaries, barcodes):
    """GeoDataFrame of the cell polygons, indexed by barcode."""
    import geopandas as gpd
    from spatialdata.models import ShapesModel
    from spatialdata.transformations import Identity

    b = cell_boundaries
    geoms = _polygons_from_ragged(b.x, b.y, b.offsets)
    index = pd.Index([barcodes[i] for i in b.barcode_index.tolist()], name="barcode")
    gdf = gpd.GeoDataFrame(geometry=geoms, index=index)
    return ShapesModel.parse(gdf, transformations={COORDINATE_SYSTEM: Identity()})


def _normalizing_transform(a, b):
    """Hartley normalization: centre on the mean, scale to mean distance
    sqrt(2). Keeps the homography least-squares problem well conditioned
    (grid indices ~1e2-1e3, pixel coordinates ~1e4-1e5)."""
    ma, mb = a.mean(), b.mean()
    s = np.sqrt(2) / max(np.mean(np.hypot(a - ma, b - mb)), 1e-12)
    return np.array([[s, 0, -s * ma], [0, s, -s * mb], [0, 0, 1.0]])


def fit_grid_homography(array_row, array_col, pxl_row, pxl_col):
    """Least-squares homography H mapping grid (array_col, array_row, 1) to
    image pixels (pxl_col, pxl_row), and its max residual in pixels.

    Space Ranger places Visium HD bins with a projective (homography)
    grid-to-image transform -- not an affine one: on the public CRC sample an
    affine fit leaves a 1.1 px residual, while a homography fits every one
    of its 516,880 bin centres to 5e-10 px. (Cell-segmentation .cloupe files
    store the same kind of 3x3 matrix explicitly, as CellSegs 'Transform'.)
    """
    X = np.asarray(array_col, dtype=np.float64)
    Y = np.asarray(array_row, dtype=np.float64)
    u = np.asarray(pxl_col, dtype=np.float64)
    v = np.asarray(pxl_row, dtype=np.float64)
    if len(X) < 4:
        return None, np.inf
    Ts, Td = _normalizing_transform(X, Y), _normalizing_transform(u, v)
    P = Ts @ np.vstack([X, Y, np.ones_like(X)])
    Q = Td @ np.vstack([u, v, np.ones_like(u)])
    x, y, up, vp = P[0], P[1], Q[0], Q[1]
    z, o = np.zeros_like(x), np.ones_like(x)
    A = np.vstack([
        np.column_stack([x, y, o, z, z, z, -x * up, -y * up]),
        np.column_stack([z, z, z, x, y, o, -x * vp, -y * vp]),
    ])
    h, *_ = np.linalg.lstsq(A, np.concatenate([up, vp]), rcond=None)
    H = np.linalg.inv(Td) @ np.append(h, 1.0).reshape(3, 3) @ Ts
    H /= H[2, 2]
    pu, pv = apply_homography(H, X, Y)
    resid = float(max(np.abs(pu - u).max(), np.abs(pv - v).max()))
    return H, resid


def apply_homography(H, x, y):
    pts = H @ np.vstack([x, y, np.ones_like(x)])
    return pts[0] / pts[2], pts[1] / pts[2]


def spot_circle_shapes(data, barcodes):
    """GeoDataFrame of 55 um Visium spots as circles (centre + radius in
    full-resolution px), indexed by barcode -- how spatialdata-io's own
    visium() reader represents them. Spots are round, on a hexagonal grid,
    so the square outlines used for Visium HD bins would be wrong."""
    import geopandas as gpd
    import shapely
    from spatialdata.models import ShapesModel
    from spatialdata.transformations import Identity

    centers = shapely.points(np.column_stack([data.pxl_col, data.pxl_row]))
    gdf = gpd.GeoDataFrame(geometry=centers, index=pd.Index(barcodes, name="barcode"))
    gdf["radius"] = float(data.scalefactors["spot_diameter_fullres"]) / 2
    return ShapesModel.parse(gdf, transformations={COORDINATE_SYSTEM: Identity()})


def bin_square_shapes(data, barcodes, max_residual_px=0.5):
    """GeoDataFrame of each bin's exact outline, indexed by barcode: the four
    grid corners (array_row +/- 0.5, array_col +/- 0.5) mapped through the
    fitted grid-to-image homography, so outlines follow the grid's real
    rotation, scale and (slight) perspective in the image. Falls back to
    circles of the bin size if the fit is poor (e.g. no usable grid
    coordinates)."""
    import geopandas as gpd
    import shapely
    from spatialdata.models import ShapesModel
    from spatialdata.transformations import Identity

    index = pd.Index(barcodes, name="barcode")
    H, resid = fit_grid_homography(data.array_row, data.array_col, data.pxl_row, data.pxl_col)
    if H is None or resid > max_residual_px:
        warnings.warn(f"Bin grid fit residual {resid:.3g} px; representing bins as circles")
        centers = shapely.points(np.column_stack([data.pxl_col, data.pxl_row]))
        gdf = gpd.GeoDataFrame(geometry=centers, index=index)
        gdf["radius"] = float(data.scalefactors["spot_diameter_fullres"]) / 2
        return ShapesModel.parse(gdf, transformations={COORDINATE_SYSTEM: Identity()})

    n = len(barcodes)
    r = data.array_row.astype(np.float64)
    c = data.array_col.astype(np.float64)
    corners = [(-0.5, -0.5), (-0.5, 0.5), (0.5, 0.5), (0.5, -0.5), (-0.5, -0.5)]  # closed ring
    gx = np.stack([c + dc for dr, dc in corners], axis=1).ravel()
    gy = np.stack([r + dr for dr, dc in corners], axis=1).ravel()
    px, py = apply_homography(H, gx, gy)
    offsets = np.arange(0, 5 * n + 1, 5, dtype=np.int64)
    geoms = _polygons_from_ragged(px, py, offsets)
    gdf = gpd.GeoDataFrame(geometry=geoms, index=index)
    return ShapesModel.parse(gdf, transformations={COORDINATE_SYSTEM: Identity()})


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def cloupe_to_spatialdata(cloupe_path, library_id=None, include_image=True, version_check=True,
                          layout_check=True):
    """Import a 10x Genomics .cloupe file into a SpatialData object.

    Unlike cloupe_to_anndata(), keeps the geometry the file holds: the exact
    cell-segmentation polygons (cell-segmentation files) or bin squares
    (binned files) as a shapes element, and the full-resolution tissue image
    as a lazily read multiscale pyramid.

    Parameters
    ----------
    cloupe_path : str
        Path to the .cloupe file. With include_image=True it must stay
        readable for as long as the image is used: pixels are read from it
        on demand.
    library_id : str, optional
        Prefix for element names, and obs['library_id']. Defaults to the
        .cloupe filename without its extension.
    include_image : bool
        Add the tissue image (lazily read multiscale pyramid).
    version_check, layout_check : bool
        As for cloupe_to_anndata().

    Returns
    -------
    spatialdata.SpatialData, with element names following
    spatialdata_io.visium_hd():
      images["<lib>_full_image"]          multiscale, scale0 = native resolution;
                                          RGB, or for multichannel fluorescence one
                                          channel per stain (named as in the file)
      cell-segmentation files:
        shapes["<lib>_cell_segmentations"]  the cell polygons
        tables["cell_segmentations"]        instance_key "cell_id"
      binned files:
        shapes["<lib>_square_<NNN>um"]      bin outlines
        tables["square_<NNN>um"]            instance_key "barcode"
      55 um Visium (v1, CytAssist) files:
        shapes["<lib>_spots"]               spot circles (radius = spot diameter / 2)
        tables["spots"]                     instance_key "barcode"
    Tables annotate their shapes element (region_key "region"); obs column
    names are sanitized for SpatialData, with the originals in
    uns["cloupe_column_names"]. Everything is in the "global" coordinate
    system: native full-resolution pixels. (spatialdata_io names its system
    after the dataset id instead, and from Space Ranger's outs/ provides
    only the 6,000 px hires image unless the separate microscope image is
    supplied.)
    """
    _require_spatialdata()
    from spatialdata import SpatialData
    from spatialdata.models import TableModel

    cloupe_path = os.path.abspath(os.path.expanduser(cloupe_path))
    if not os.path.exists(cloupe_path):
        raise FileNotFoundError(cloupe_path)
    lib = library_id or _derive_sample_name(cloupe_path)

    data = read_cloupe(cloupe_path, include_image=False, version_check=version_check,
                       include_boundaries=True, layout_check=layout_check,
                       extra_bytes_per_nonzero=8)  # the table's layers["counts"] copy
    print("Building SpatialData object...")

    # Element and key names follow spatialdata_io.visium_hd() (the scverse
    # reader for Space Ranger's own outs/), so code written against one
    # works on the other. Its cell polygons and counts are identical to ours
    # on the public Kidney sample (all 148,056 polygons exactly equal, 0
    # differing count entries).
    shapes = {}
    instance_key = "barcode"
    if data.cell_boundaries is not None:
        table_name = "cell_segmentations"
        region = f"{lib}_cell_segmentations"
        instance_key = "cell_id"
        shapes[region] = cell_boundary_shapes(data.cell_boundaries, data.barcodes)
        missing = data.n_barcodes - data.cell_boundaries.n_polygons
        if missing:
            warnings.warn(f"{missing} cell(s) have no polygon in the file; they are in the "
                          "table but not in the shapes element")
    elif data.has_spatial and data.format_info.get("layout") == "visium_spots":
        table_name = "spots"
        region = f"{lib}_spots"
        shapes[region] = spot_circle_shapes(data, data.barcodes)
    elif data.has_spatial:
        bin_um = data.scalefactors.get("bin_size_um")
        table_name = f"square_{int(round(bin_um)):03d}um" if bin_um else "bins"
        region = f"{lib}_{table_name}"
        shapes[region] = bin_square_shapes(data, data.barcodes)
    else:
        table_name, region = "table", None

    adata = anndata_from_cloupe_data(data, lib)
    del data
    # SpatialData tables only allow [A-Za-z0-9_.-] in column names; Space
    # Ranger's own clustering names ("Gene Expression K-means (K=2)") and
    # most user cell-track names don't qualify. Sanitize with spatialdata's
    # own function and keep the original names, as Loupe2R does in Misc().
    from spatialdata import sanitize_table
    before = list(adata.obs.columns)
    sanitize_table(adata, inplace=True)
    renamed = {new: old for old, new in zip(before, adata.obs.columns) if old != new}
    if renamed:
        adata.uns["cloupe_column_names"] = renamed
    if region is not None:
        adata.obs["region"] = pd.Categorical([region] * adata.n_obs)
        adata.obs[instance_key] = adata.obs_names.astype(str)
        table = TableModel.parse(adata, region=region, region_key="region",
                                 instance_key=instance_key)
    else:
        table = TableModel.parse(adata)

    images = {}
    if include_image:
        cl = Cloupe(cloupe_path, load_csr=False)
        tile_reader = TileReader.from_cloupe(cl, cloupe_path)
        if tile_reader is None:
            warnings.warn("No tissue image found in this .cloupe file")
        else:
            channels = image_channels(cl)
            if is_multichannel_fluorescence(channels):
                readers = [TileReader.from_cloupe(cl, cloupe_path, tile_set=c["tile_set"])
                           for c in channels]
                images[f"{lib}_full_image"] = lazy_multiscale_image(
                    tile_reader, channel_readers=readers,
                    channel_names=[c["name"] for c in channels])
            else:
                images[f"{lib}_full_image"] = lazy_multiscale_image(tile_reader)

    sdata = SpatialData(images=images, shapes=shapes, tables={table_name: table})
    print(f"Done!  {table.n_obs} observations  |  shapes: {list(shapes)}  |  "
          f"image: {list(images) or 'none'}")
    return sdata
