# Loupe2R: halve tissue-image memory with an integer array

Moved here from `Loupe2R/CLAUDE.md` "Future work" on 2026-11-27. **Status: possible future
thought — not scoped or started beyond this note.**

## Now

`cloupe_to_seurat()` loads the stitched image as a `double` array (8 bytes per channel per
pixel). That is what hit R's vector memory limit on large images, before `px_per_bin` bounded
the image size. After roadmap Phase 2 the image arrives from Python as uint8 through
reticulate rather than through `png::readPNG()`, but it is still converted to double [0, 1] for
Seurat.

## Proposed

Store an **integer**-typed array (same dims, values 0–255) instead. Confirmed against the
installed Seurat 5.5.1: the `image` slot of `VisiumV1`/`VisiumV2`/`SliceImage` is formally
typed `"array"`, with no validity function, and only checks that structural class, not
`typeof`. A plain integer array passes `is(x, "array")` and constructs a `VisiumV1`
successfully. A `nativeRaster` (from `readPNG(..., native = TRUE)`, about one packed int per
pixel) fails `is(x, "array")` and can't be used as-is. This would halve the R-side image memory
on top of what `px_per_bin` already saves.

## Not verified

Whether `SpatialDimPlot()`/`SpatialFeaturePlot()` render correctly from an integer 0–255 array
instead of a double [0, 1] one. R's `as.raster()` is documented to treat integer input as
0–255, so it should work, but this hasn't been rendered.

## Trigger

A user hits R-side image memory limits even at the default `px_per_bin`, or this comes up
while Phase 2.4 rewrites the image path anyway. Check rendering before switching.
