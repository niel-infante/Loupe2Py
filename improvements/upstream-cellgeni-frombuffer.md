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

## To do

Open a PR against `github.com/cellgeni/cloupe` with the frombuffer change alone (no other local
edits), with before/after timing on a public file. If it merges, re-vendor at the new pinned
commit and drop our local patch comment.

## Trigger

After the 2027-01-04 resubmission.
