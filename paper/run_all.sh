#!/bin/bash
# Regenerate every table and figure of the Loupe2R / Loupe2Py paper from the
# public 10x Genomics data.
#
#   paper/run_all.sh
#
# Environment:
#   LOUPE_PAPER_DATA   data directory (default paper/data); ~70 GB for table1 + tableS1
#   PYTHON, RSCRIPT    interpreters (default python, Rscript); PYTHON needs
#                      loupe2py[spatialdata], scanpy, spatialdata-io, tifffile, zarr
#   RETICULATE_PYTHON  the Python Loupe2R should use (normally = PYTHON)
#   LOUPE2R_SRC        optional: load Loupe2R from a source checkout
#   SKIP_DOWNLOAD=1    data already in place
#   SKIP_BENCHMARK=1   skip Table 2 and the image benchmark (about an hour;
#                      run them on an idle machine)
# Written for bash 3.2 (macOS /bin/bash).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export PYTHON=${PYTHON:-python}
export RSCRIPT=${RSCRIPT:-Rscript}
export LOUPE_PAPER_DATA=${LOUPE_PAPER_DATA:-$HERE/data}
export RETICULATE_PYTHON=${RETICULATE_PYTHON:-$(command -v "$PYTHON")}

step() {
  echo; echo "==== $1"; shift
  t0=$(date +%s)
  "$@"
  echo "==== done in $(( $(date +%s) - t0 )) s"
}

if [ "${SKIP_DOWNLOAD:-0}" != 1 ]; then
  step "download + verify data" bash "$HERE/00_download.sh" table1 tableS1 annotated
fi
step "record software environment" bash "$HERE/env/capture.sh"
step "Table 1, Python"              "$PYTHON" "$HERE/table1_concordance.py"
step "Table 1, R"                   "$RSCRIPT" "$HERE/table1_concordance.R"
if [ -f "$LOUPE_PAPER_DATA/annotated/Messy.cloupe" ]; then
  step "Table S3, Python"           "$PYTHON" "$HERE/table1_annotations.py"
  step "Table S3, R"                "$RSCRIPT" "$HERE/table1_annotations.R"
else
  echo "==== Table S3 skipped: $LOUPE_PAPER_DATA/annotated/ not present (not yet deposited)"
fi
step "Table 1, render"              "$PYTHON" "$HERE/table1_render.py"
step "Table S1"                     "$PYTHON" "$HERE/tableS1_support_matrix.py"
step "Figure 1"                     "$PYTHON" "$HERE/figure1.py"
step "Figure 2"                     "$PYTHON" "$HERE/figure2.py"
if [ "${SKIP_BENCHMARK:-0}" != 1 ]; then
  step "Table 2 (benchmark)"        bash "$HERE/table2_benchmark.sh"
  step "Image benchmark"            bash "$HERE/image_benchmark.sh"
  step "Figure 3"                   "$PYTHON" "$HERE/figure3.py"
  step "Figure 3, dumbbell (log)"   "$PYTHON" "$HERE/figure3_dumbbell.py"
  step "Figure 3, dumbbell (linear)" "$PYTHON" "$HERE/figure3_dumbbell.py" --linear
fi
echo; echo "All outputs: $HERE/results and $HERE/figures"
