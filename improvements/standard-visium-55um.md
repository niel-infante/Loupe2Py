# Standard Visium (55 µm spots): v1 and CytAssist support

Scoped 2026-11-27. **Status: future work — attempt only if roadmap Phase 4 is finished by
~2026-12-13.** May land before the 2027-01-04 resubmission, may not; logged here so it isn't
lost either way.

Reviewer 2 (#6) asked whether 55 µm Visium v1/CytAssist files work. The revision's decision
(roadmap D2) is to test them, refuse them with an explicit error unless they pass full
validation, and retitle the paper to Visium HD. This entry is what "full support" would take.

## Now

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
