# Loupe2Py - Claude Code Guide

## Project Overview

Loupe2Py imports 10x Genomics `.cloupe` files (including Visium HD, binned and cell-segmentation modes) into squidpy-ready `AnnData` objects. All `.cloupe`-format parsing lives in [`cloupe_extract`](cloupe_extract/), a separate Python package that lives inside this same repo but is independently pip-installable — `Loupe2R` (the Seurat sibling package) depends on `cloupe_extract` directly, via `reticulate`, without going through `loupe2py` at all. `loupe2py` itself has no format-specific parsing code of its own; `src/loupe2py/anndata_io.py` builds an `AnnData` object from the generic files `cloupe_extract.extract_cloupe()` writes.

## Key Files

| File | Purpose |
|---|---|
| `src/loupe2py/anndata_io.py` | Builds the `AnnData` object from `cloupe_extract.extract_cloupe()`'s output files — this package's own, novel logic. |
| `src/loupe2py/__init__.py` | Re-exports `cloupe_to_anndata` (own) and `extract_cloupe` (from `cloupe_extract`, for convenience/backward compatibility) as the public API. |
| `tests/test_anndata_io_helpers.py` | Unit tests for `anndata_io.py`'s pure-logic helpers. |
| `tests/test_integration_visium_hd.py` / `test_integration_cellseg.py` | Opt-in exact comparisons with Space Ranger's own output on the public CRC (8 µm bins, `LOUPE2PY_TEST_DIR=<data>/crc_dataset`) and Kidney (cell segmentation, `LOUPE2PY_CELLSEG_TEST_DIR=<data>/kidney_cellseg`) samples; data from `paper/00_download.sh table1`. Expected values in `tests/fixtures/*_expected.json` come from Space Ranger's own files (`tests/fixtures/make_fixtures.py`); Loupe2R carries copies. `test_integration_annotations.py` (`LOUPE2PY_ANNOTATED_TEST_DIR=<data>/annotated`) checks Loupe Browser cell tracks against Loupe Browser's own CSV export. |
| `paper/` | Reproduction package for the JBT paper: one script per table/figure, `00_download.sh` + `datasets.tsv` (public data, SHA-256), `run_all.sh`. See `paper/README.md`. |
| `cloupe_extract/` | The extraction core itself — see [its own `CLAUDE.md`](cloupe_extract/CLAUDE.md). |

## When a new SpaceRanger version is released

Because all `.cloupe`-format parsing lives in `cloupe_extract`, check [its `CLAUDE.md`](cloupe_extract/CLAUDE.md) first — that's where the format-version guard, the `Matrices`-section synthetic-row handling, and the SpaceRanger-output-column checks belong.

Separately, re-run `test_integration_visium_hd.py`/`test_integration_cellseg.py` against a real sample from the new version: they read official SpaceRanger output directly for cross-checking, so a new SpaceRanger version adding, renaming, or restructuring those columns could silently make the comparisons less thorough than they look, even if the tests still pass without error.

## Future work and the paper revision

Planned and possible work for all three packages (`cloupe_extract`, `loupe2py`, `Loupe2R`) is tracked in [`improvements/`](improvements/INDEX.md), following the same convention as BaitBench: one file per improvement, each with a status line, indexed in `INDEX.md`.

**The JBT revision (due 2027-01-04) is governed by [`improvements/paper-revision-roadmap.md`](improvements/paper-revision-roadmap.md)** — read it before changing extraction behavior, since several of its phases change what `cloupe_extract` returns. In particular, cell-segmentation polygon output is no longer deferred: it is roadmap Phase 3, as a new `cloupe_to_spatialdata()` (`spatialdata` `ShapesModel` for polygons, not polygons bolted onto plain `AnnData`, which has no native slot for them).
