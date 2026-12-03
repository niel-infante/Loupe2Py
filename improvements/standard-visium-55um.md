# Standard Visium (55 µm spots): v1 and CytAssist support

Scoped 2026-11-27, updated 2026-11-30. **Status: DONE 2026-12-03 for every standard Visium slide type**: v1, CytAssist 6.5 mm
(V4) and CytAssist 11 mm (V5), by approach A below.
- **Results:** all six public samples are exact, grid included, and the three held-out samples
  pass. `cloupe_to_anndata()` matches squidpy's `read.visium()` (positions, grid, spot size,
  hexagonal neighbour graph); `cloupe_to_seurat()` matches `Load10X_Spatial()`;
  `cloupe_to_spatialdata()` spot circles match `spatialdata_io.visium()`.
- **Fix found on the way:** Loupe2R had been building bins and spots as `VisiumV1` with no spot
  radius, so 55 µm spots plotted almost invisibly. It now builds a `VisiumV2` the way Seurat does.
- **Slide types:** Space Ranger's own list (`--unknown-slide`) has three spot layouts: `visium-1`
  (V1), `visium-2` (V4) and `visium-2-large` (V5). Visium HD needs no table, because its barcodes
  encode the grid.
- **Still future work:** a new slide type, if 10x adds one. Add a public sample of it to
  `cloupe_extract/tools/build_spot_grids.py`; until then it is refused.
- **Untested combination:** 55 µm files from Space Ranger 3.x/4.x. Their format versions are
  validated for HD, but not yet on a spot file.

Reviewer 2 (#6) asked whether 55 µm Visium v1/CytAssist files work. The revision's decision
(roadmap D2) is to test them, refuse them with an explicit error unless they pass full
validation, and retitle the paper to Visium HD. This entry is what "full support" would take.

## Measured 2026-11-30 (roadmap Phase 4): only the grid indices are wrong

Tested on three public samples with `read_cloupe(version_check=False, layout_check=False)`
against their official `outs/`:
- `V1_Adult_Mouse_Brain` (Space Ranger 1.1.0)
- `Visium_FFPE_Mouse_Brain_IF` (1.3.0)
- `CytAssist_FFPE_Human_Breast_Cancer` (2.0.0)

**Everything is exact except array_row/array_col.** Exact on all three:
- the barcode and feature sets;
- the full matrix (0 differing entries);
- pixel positions (max |Δ| 0 px);
- spot diameter (the third `Spatial` coordinate is the spot diameter in px, equal to
  `spot_diameter_fullres`);
- UMAP (≤4.8e-7; Space Ranger 1.x wrote fewer decimals);
- 10/10 clusterings.

These files also carry a t-SNE projection, listed before UMAP.

So the whole job is the grid indices. Their format versions (container 4.1.0 / 5.1.0 / 6.2.0,
matrix 3.0.0) are outside `_TESTED_VERSIONS`, so the version guard refuses them today. The new
layout check (`detect_layout()` → "visium_spots", `UnsupportedLayoutError`) refuses them too,
covering any future 55 µm file whose format versions happen to match HD's (Space Ranger 4.x
processes standard Visium as well). With `layout_check=False` they are read with
array_row/array_col left at 0, not mis-rounded.

## Measured 2026-12-03: the grid indices are a fixed property of the slide type

Every Space Ranger `tissue_positions` file lists **all** spots of the capture area, including
those outside the tissue (4,992 for 6.5 mm slides), with their `array_row`/`array_col`. Compared
across the four public 55 µm samples:

| Pair | Slide type (`chemistry_description`) | Shared barcodes | Same grid position |
|---|---|---|---|
| V1 Adult Mouse Brain vs V1 FFPE Mouse Brain IF | Spatial 3′ v1 | 4,992 | 4,992 |
| CytAssist Breast vs CytAssist Breast + protein | Visium V4 Slide | 4,992 | 4,992 |
| any v1 vs any V4 | — | 0 | — |

So the barcode → (array_row, array_col) map is the same on every slide of a type, and the barcode
sets of different types do not overlap, so the type can be identified from the barcodes alone.

**Approach A, lookup table: recommended, exact.**
- **Table:** one barcode → grid table per slide type, derived from public 10x `tissue_positions`
  files (CC BY 4.0, attributed) rather than copied from Space Ranger's own files.
- **Size:** 4,992 rows × 2 types, about 100 KB as text.
- **Coverage:** v1 and V4 (CytAssist 6.5 mm) first, then V5 (CytAssist 11 mm) the same day: three
  public 11 mm samples agree on all 14,336 spots (128 × 224 grid). Unrecognised barcodes stay refused.
- **Validation must not be circular:** build each table from one sample and test on the other
  one of the same type. Cross-check against geometry: the indices must match the pixel
  positions' lattice up to a shift.

**Approach B, geometry only (lattice fit): not enough on its own.**
- **Fit:** an affine grid → pixel fit is within 0.5 px on all four samples, and a quick lattice
  fit recovered the indices exactly *up to a constant shift* on 3 of 4 (the fourth failed on a
  lattice-orientation heuristic, fixable).
- **The gap:** pixel positions alone cannot fix the shift. Which spot is (0, 0) needs an anchor.
  The file's `Fiducials` projection (555 points on v1, 490 on V4) could provide one, but only
  with a model of each slide type's fiducial frame. More work, and still per slide type.
- **Use instead as:** a fallback for unknown slide types (relative indices only, clearly
  labelled), or as the independent cross-check in A.

**Work for full support (approach A):**
1. Script to build the tables from public `tissue_positions` files, committed with its output
   (`cloupe_extract/src/cloupe_extract/data/`), plus provenance. ~0.5 day.
2. `read_cloupe()`: detect the slide type from the barcodes and assign indices from the table.
   - `layout_check` accepts `visium_spots` on a recognised slide and still refuses an
     unrecognised one.
   - Add the validated format versions (container 4.1.0 / 5.1.0 / 6.2.0, matrix 3.0.0) to
     `_TESTED_VERSIONS`.
   - ~0.5 day.
3. Front ends: check the 55 µm object is correct downstream.
   - **Seurat:** VisiumV2 spot radius / `spot` scale factor, `SpatialDimPlot`, compared with
     `Load10X_Spatial()` on the same sample.
   - **squidpy:** `spatial_neighbors(coord_type="grid", n_neighs=6)` gives the hex neighbours.
   - ~0.5 day.
4. Tests (hold-out validation), Table S1 re-run (the four rows become "validated"), README
   support matrix, NEWS. ~0.5 day.

**Paper impact:** the title can stay "Visium" rather than narrowing to "Visium HD". The support
matrix names the slide types validated (v1, CytAssist 6.5 mm V4).

## Now (before 2026-11-30)

Every piece of position handling assumes Visium HD:

- `parse_array_position()` (`cloupe_extract/src/cloupe_extract/extract.py`) parses grid position
  from HD barcodes (`s_008um_00269_00526-1`). Standard Visium barcodes are plain 16-mers
  (`AAACAAGTATCTCCCA-1`) and carry no position, so the fallback is
  `round(pixel / bin_size_px)`. That fallback is already known to be wrong for HD (several
  hundred bins off, see the `_HD_BARCODE_RE` comment), and is undefined for 55 µm files: we
  don't yet know whether their `Spatial` projection has the third `bin_size_px` array at all.
  If it doesn't, array_row/col become (0, 0) for every spot.
- `spot_diameter_fullres` comes from `bin_size_px`, or a nominal 10 µm cell for cell-seg. Neither
  is right for 55 µm spots.
- `in_tissue` is hard-coded to 1. That is correct for HD files, which only contain filtered
  barcodes, but not verified for v1.

## Proposed

1. **Array position by lattice fit.** Standard Visium spots lie on a hexagonal lattice: 100 µm
   centre-to-centre, `array_col` steps by 2 along a row, and alternate rows are offset by one.
   Fit the affine map from (array_row, array_col) to pixel coordinates using the spot centres
   themselves: estimate the two lattice vectors from nearest-neighbour displacement vectors,
   then round to integer lattice indices. Anchor the origin to the official convention, then
   verify **exact** agreement with official `tissue_positions.csv` on every public sample
   tested, not just correlation. Don't ship the barcode→coordinate whitelists from the Space
   Ranger distribution; redistributing them is probably not permitted by its licence.
2. **Spot diameter** = 55 µm / `MicronsPerPixel`, if the file provides mpp. Otherwise derive it
   from the fitted lattice: 100 µm pitch ⇒ mpp.
3. **Fiducials**: the `Fiducials` projection is already present in HD files (73 points on CRC).
   Check what it holds for v1.
4. **Images**: v1 files carry the microscope image, and CytAssist files may carry both the
   CytAssist and the microscope image. Check which one `SpatialImageTiles[0]` is and whether
   there is more than one tile set.

## Validation required before claiming support

Public v1 (Space Ranger 1.x/2.x) and CytAssist (2.x/3.x) samples, compared against their
official `outs/`. Require exact barcode set, full-matrix equality, exact array_row/col, position
max abs diff, and spot diameter. Same bar as the HD rows in Table 1.

## Trigger

Roadmap Phase 4 finished early, or a user or reviewer asks for 55 µm data specifically.
