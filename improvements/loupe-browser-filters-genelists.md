# Import Loupe Browser filters and gene lists

Scoped 2026-12-03 from the Loupe Browser 9.1.0-annotated Mouse Ovary file (paper Table 1b,
`<data>/annotated/Messy.cloupe`). **Status: future work, after the revision** (decided
2026-12-03): importing gene lists, importing filter rules as text, and evaluating filters
to a per-cell TRUE/FALSE are all deferred; the paper says these sections are stored but not imported.

Loupe Browser saves more than cell tracks into a `.cloupe`. Saving the annotated file added
three sections to `next_index_block`, next to `CellTracks`:

| Section | What it holds | Imported today |
|---|---|---|
| `BoolFilters` | Saved filters | no |
| `GeneLists` | Saved gene (feature) lists | no |
| `SpatialImageSettings` | Display settings: brightness, contrast, rotation, flip, fiducials on/off | no (display only; not worth importing) |

Each entry is `{Name, Uuid, FormatVersion "1.0.0", Contents}`. `Contents` points at a small
block: Kind 25 (gene lists, filters) or 27 (image settings), `CompressionType` 1. The block
decodes to plain UTF-8 JSON with no further decompression.

## Gene lists: small

Content seen: `{"name": "Untitled List", "genes": [], "combineMethod": "log2sum"}`.

- **Unknown:** the list in the test file was empty, so we don't yet know whether `genes` holds
  feature IDs, names or indices.
- **Need:** a saved list with a few genes, including a duplicated gene name if possible.
- **Import:** `uns["loupe_gene_lists"]` / `Misc(srt, "loupe_gene_lists")`: name → list of
  features plus `combineMethod`, with features resolved to the object's own feature names.
- **Effort:** about half a day with tests, once a non-empty list exists.

## Filters: two levels

Content seen, for a filter "My Filter":

```json
{"logic": {"and": [{"and": [
   {"of": {"cluster.uuid_index": "a3d6fa3f-3382-43ca-bfa0-1973f621c223:1"}},
   {">": [{"feature_id": "ENSMUSG00000035158"}, 0.000000]}]}]},
 "name": "My Filter"}
```

A filter is a **rule**, not a stored set of cells: JsonLogic-style operators over
category membership and feature values.
- **`of` / `cluster.uuid_index`:** `"<uuid>:<i>"`, the i-th (0-based) category of a clustering or
  cell track.
- **The UUID points at what the user sees.** Here it is the cell track `Graph-based (Override)`
  (the renamed clusters), not Space Ranger's clustering. Cell tracks carry `OverrideUuid`,
  linking an override to the clustering it renames.
- **Ground truth:** the user's "Filtered Group" was made from this filter. Evaluating the rule
  (category index 1 = the second cluster, and raw count of ENSMUSG00000035158 > 0) gives exactly
  its 3 cells.

**Level 1, import the rule (small, ~half a day):**
- store the JSON per filter;
- add a readable form with UUIDs and indices resolved to track and category names, e.g.
  `Graph-based (Override) == "Renamin'" AND ENSMUSG00000035158 > 0`.

  No semantics are assumed beyond naming.

**Level 2, evaluate the rule to a per-cell TRUE/FALSE (larger, 1–2 days plus Loupe Browser
time):**
- **Pin down the semantics.** Which operators the UI can produce (and/or/not, `>`, `>=`,
  `<`, `<=`, ranges?), and whether feature thresholds are on raw counts or on Loupe's
  normalised or log values. `> 0` cannot tell these apart. Also whether filters can use
  per-cell metrics (UMI count, features detected, mitochondrial %) and how those appear.
- **Ground truth from Loupe Browser:** a handful of filters covering the UI's options, each
  saved as a group and exported (as for "Filtered Group").
- **Implement** a small evaluator. Refuse, with a message, any operator not yet seen rather
  than guess.
- **Risk:** the semantics are undocumented. Partial support plus refusal is the safe shape.

## Also worth recording

The override relation: `Graph-based (Override)` replaces `Graph-based`. Today both arrive as
separate columns; recording which clustering an override renames (in `uns`/`Misc`) is a
few lines of code.

## Trigger

After the revision, or a user request. Gene lists first need a saved non-empty list (to see how
genes are stored); filter evaluation needs ground-truth groups for a range of filters.
