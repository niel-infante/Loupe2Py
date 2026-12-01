#!/bin/bash
# Record the software environment the tables and figures were made with:
#   env/python-packages.txt   name==version of every installed Python package
#   env/R-sessionInfo.txt     R sessionInfo() with Loupe2R, Seurat and friends attached
# Local paths (home directories) are removed. Written for bash 3.2.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python}
RS=${RSCRIPT:-Rscript}

{
  echo "# $("$PY" --version 2>&1)  ($(uname -sm))"
  "$PY" -m pip list --format=freeze 2>/dev/null
} | sed -E 's#/(Users|home)/[^/ ]+#~#g' > "$HERE/python-packages.txt"

"$RS" -e '
src <- Sys.getenv("LOUPE2R_SRC", "")
if (nzchar(src)) suppressMessages(devtools::load_all(src, quiet = TRUE)) else
  suppressPackageStartupMessages(library(Loupe2R))
suppressPackageStartupMessages({library(Seurat); library(arrow); library(sf); library(hdf5r)})
print(sessionInfo())
cat("\nreticulate python:", reticulate::py_config()$python, "\n")
' 2>/dev/null | sed -E 's#/(Users|home)/[^/ ]+#~#g' > "$HERE/R-sessionInfo.txt"
echo "wrote $HERE/python-packages.txt and $HERE/R-sessionInfo.txt"
