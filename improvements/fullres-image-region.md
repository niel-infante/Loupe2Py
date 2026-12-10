# Full-resolution image of a selected region

Scoped 2026-12-10. **Status: future work, after the revision.** The paper can mention it
in one line in the Discussion. Estimate: 1–2 days for both front ends, tests included.

## Why

Loading the whole tissue image at native resolution is prohibitive. Measured by
`paper/image_benchmark.sh` (Python, M1 Pro, 32 GB):

| Sample | Whole image, native | Time | Peak memory | As an R double array |
|---|---|---|---|---|
| Kidney (0.274 µm/px) | 32,674 × 43,999 (1.4 Gpx) | 49 s | 15.3 GB | 35 GB |
| CRC (0.274 µm/px) | 75,250 × 48,740 (3.7 Gpx) | 4.5 min | 37.9 GB (swapping) | 88 GB |

The default (2 µm per pixel) covers whole-tissue views. Looking closely at one structure, at
the level of single bins or cells, needs native resolution, but only in a small area.
A 1 mm × 1 mm window at native resolution (about 3,650 × 3,650 px) took **0.5 s and
0.28–0.34 GB** on either sample. Its cost depends on the window size, not the slide.

## What already exists

- **Core.** `stitch_image(cl, region=(x0, y0, x1, y1))` in `cloupe_extract/extract.py`
  reconstructs a window in native pixel coordinates. It decodes only the tiles that
  intersect the window, at any pyramid level (`target_size=`). Figures 1 and 2 already use
  it. It is not part of the public API: there is no front-end function, and nothing turns
  microns or barcodes into a window.
- **Python, SpatialData.** `cloupe_to_spatialdata()` already gives this. Its image is a lazy
  multiscale pyramid read from the `.cloupe` on demand, so slicing `scale0` or using
  `spatialdata.bounding_box_query()` reads only the window. Document it; don't duplicate it.
- **Python, AnnData** and **R, Seurat** load one materialized image for the whole slide at
  `um_per_px`. Neither has a way to get a native-resolution window.

## Proposed

1. **Core: `read_image_region(cloupe_path, region, units="px" | "um", um_per_px=None)`.**
   - Returns a uint8 array, plus the window's origin and µm per pixel.
   - `region` is `(x0, y0, x1, y1)` in full-resolution pixels (the same frame as
     `obsm['spatial']`, `GetTissueCoordinates(scale = NULL)` and Space Ranger's
     `pxl_*_in_fullres`) or in microns.
   - Also takes a set of barcodes: a cluster, an annotation or a selection, padded by a
     margin and turned into their bounding box.
   - Warns before materializing a window larger than a set size. `um_per_px`
     applies here too, so a large window can be read at an intermediate resolution.
2. **loupe2py: `cloupe_image_region()`.**
   - Returns the array and its extent, ready for `imshow(extent=...)` under
     `obsm['spatial']`.
   - Optionally, `cloupe_to_anndata(..., image_region=)` stores the window as an extra
     `uns['spatial'][lib]['images']` entry.
     - Check first how `sc.pl.spatial` / squidpy handle an image that does not start at the
       origin. `sc.pl.spatial(crop_coord=...)` assumes the image covers the whole slide.
3. **Loupe2R: `cloupe_image_region()`** returning a raster plus its bounding box in
   full-resolution pixels, for `ggplot2::annotation_raster()` under the coordinates from
   `GetTissueCoordinates()`.
   - Optionally, `cloupe_to_seurat(..., image_region=)` returns the object subset to the
     barcodes in the window, with a VisiumV2 image of the window.
     - Seurat images have no origin offset, so that object's coordinates would have to be
       shifted by the window's origin. That breaks exact equality with the official
       positions, so record the offset in `Misc()` and keep `Tool()`'s original coordinates.
       This is the harder half; do the raster function first.
   - Store the window as an integer array, not double: see [[r-integer-image-array]].
     A 1 mm window is 40 MB as uint8 and 320 MB as R doubles. A 3 mm window is 2.9 GB as
     doubles.
4. **Validation.**
   - A window from the `.cloupe` is pixel-identical to the same window of the source
     microscope image (`.btf`). `paper/image_identity.py` already checks the whole image;
     reuse it for windows that cross tile boundaries and the image edge.
   - Unit test: a synthetic tile pyramid, with windows aligned to tiles, off tiles, and
     touching the edge.
   - Coordinates: the image's extent puts official bin and cell positions on the right
     pixels, checked with the same approach as Figure 1's bin-outline inset.

## Not in scope

Interactive pan and zoom. That is what Loupe Browser and napari-spatialdata are for, and the SpatialData output already feeds napari.

## Trigger

A user wants native resolution for part of a slide in R or AnnData, or a reviewer asks how
to view single bins at full resolution.
