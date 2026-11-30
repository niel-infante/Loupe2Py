# Offer the parser speed-up upstream to cellgeni/cloupe

Scoped 2026-11-27. **Status: after the revision — courtesy, not blocking.**

Roadmap Phase 2.1 patches our vendored copy (`cloupe_extract/src/cloupe_extract/_vendor/cloupe.py`)
to decode the CSR arrays, projections and UMICounts with `np.frombuffer` instead of
`struct.unpack`. On the CRC sample (217 M nonzero counts), `struct.unpack` builds Python tuples
of 217 M floats and 2 × 217 M ints, several GB of Python objects, and is the largest single
cost in extraction.

The change is general: it doesn't depend on anything Loupe2Py-specific. Upstream would benefit
from it, and taking it upstream would shrink our local divergence back toward zero, which is the
vendoring rule in `cloupe_extract/CLAUDE.md`.

## Also worth offering: the BGZF member index (found 2026-11-30)

The compressed array blocks are BGZF (blocked gzip) with an uncompressed member-offset `Index`
sub-block, documented in `cloupe_extract/CLAUDE.md` ("Count-matrix blocks"). Upstream reads
every block with a single `GzipFile.read()`. Members can instead be decompressed in parallel
threads (our `_matrix.py`; indices 5.3 s → 2.9 s on CRC) and streamed without holding a whole
decompressed array. Ours is a separate module that is not vendored, so offering it is optional.
A short issue describing the layout may be the more useful contribution.

## To do

Open a PR against `github.com/cellgeni/cloupe` with the frombuffer change alone (no other local
edits), with before/after timing on a public file. If it merges, re-vendor at the new pinned
commit and drop our local patch comment.

## Trigger

After the 2027-01-04 resubmission.
