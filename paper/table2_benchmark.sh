#!/bin/bash
# Table 2: load time and peak memory of Loupe2R / Loupe2Py vs. the standard
# readers of Space Ranger output, on the same two samples as Table 1.
#
#   paper/table2_benchmark.sh            -> results/table2_raw.tsv, table2.md, table2.tsv
#
# Each (sample, reader) is run REPS times (default 3) as its own process under
# /usr/bin/time, interleaved (rep 1 of everything, then rep 2, ...) so slow
# drift in machine load spreads over all readers. Table 2 reports medians.
# Run on an otherwise idle machine: other memory-heavy jobs slow the larger
# reads (see paper/README.md).
#
# Environment: PYTHON (default python), RSCRIPT (default Rscript), REPS,
# LOUPE_PAPER_DATA, LOUPE2R_SRC (optional), RETICULATE_PYTHON.
# Written for bash 3.2 (macOS /bin/bash).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python}
RS=${RSCRIPT:-Rscript}
REPS=${REPS:-3}
SAMPLES=${SAMPLES:-"crc kidney"}
CASES_R=${CASES_R:-"loupe2r loupe2r_noimage seurat_load10x seurat_h5"}
CASES_PY=${CASES_PY:-"loupe2py loupe2py_noimage loupe2py_spatialdata scanpy_h5 spatialdata_io"}
OUT="$HERE/results/table2_raw.tsv"
TMP=$(mktemp -d)
mkdir -p "$HERE/results"

if [ "$(uname)" = Darwin ]; then
  TIME="/usr/bin/time -l"
  {
    echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "cpu: $(sysctl -n machdep.cpu.brand_string)"
    echo "memory_bytes: $(sysctl -n hw.memsize)"
    echo "os: macOS $(sw_vers -productVersion)"
  } > "$HERE/results/table2_machine.txt"
else
  TIME="/usr/bin/time -v"
  {
    echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
    echo "memory_bytes: $(awk '/MemTotal/{print $2*1024}' /proc/meminfo)"
    echo "os: $(uname -sr)"
  } > "$HERE/results/table2_machine.txt"
fi

printf "sample\tcase\tlang\trep\tstatus\tload_s\twall_s\tpeak_footprint_bytes\tmax_rss_bytes\tn_obs\tn_var\n" > "$OUT"

field() {  # field <key> <RESULT line>
  echo "$2" | tr '\t' '\n' | awk -F= -v k="$1" '$1 == k {print $2}'
}

run() {
  lang=$1; c=$2; s=$3; rep=$4
  if [ "$lang" = r ]; then
    $TIME "$RS" "$HERE/bench/bench_r.R" "$c" "$s" > "$TMP/out" 2> "$TMP/err"
  else
    $TIME "$PY" "$HERE/bench/bench_py.py" "$c" "$s" > "$TMP/out" 2> "$TMP/err"
  fi
  status=$?
  res=$(grep '^RESULT' "$TMP/out" | tail -1)
  if [ "$(uname)" = Darwin ]; then
    wall=$(awk '$2 == "real" {print $1}' "$TMP/err" | tail -1)
    peak=$(awk '/peak memory footprint/ {print $1}' "$TMP/err" | tail -1)
    rss=$(awk '/maximum resident set size/ {print $1}' "$TMP/err" | tail -1)
  else
    wall=$(awk -F': ' '/Elapsed \(wall clock\)/ {n=split($2,t,":"); s=0; for(i=1;i<=n;i++) s=s*60+t[i]; print s}' "$TMP/err")
    rss=$(awk -F': ' '/Maximum resident set size/ {print $2*1024}' "$TMP/err")
    peak=""
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$s" "$c" "$lang" "$rep" "$status" \
    "$(field elapsed "$res")" "$wall" "$peak" "$rss" "$(field n_obs "$res")" "$(field n_var "$res")" >> "$OUT"
  printf "  %-7s %-22s rep %s: status %s, load %ss, wall %ss, peak %s\n" "$s" "$c" "$rep" "$status" \
    "$(field elapsed "$res")" "$wall" "$peak"
  if [ "$status" != 0 ]; then
    echo "    --- last lines of stderr ---"; tail -5 "$TMP/err" | sed 's/^/    /'
  fi
}

for rep in $(seq 1 "$REPS"); do
  echo "== rep $rep of $REPS"
  for s in $SAMPLES; do
    for c in $CASES_R; do run r "$c" "$s" "$rep"; done
    for c in $CASES_PY; do run py "$c" "$s" "$rep"; done
  done
done
rm -rf "$TMP"
"$PY" "$HERE/table2_render.py"
