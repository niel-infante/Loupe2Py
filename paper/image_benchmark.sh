#!/bin/bash
# Tissue-image cost: time and peak memory to reconstruct the tissue image from
# the .cloupe at the default 2 um per pixel, at full (native) resolution, and
# as a 1 mm x 1 mm native-resolution window, on the Table 1/2 samples.
# Backs the full-resolution numbers in the Results text next to Table 2.
#
#   paper/image_benchmark.sh      -> results/image_benchmark_raw.tsv, image_benchmark.md, .tsv
#
# Each (sample, case) runs as its own process under /usr/bin/time. REPS
# defaults to 1: full resolution on CRC takes minutes and its peak memory
# footprint (~38 GB) exceeds a 32 GB machine's RAM, so it swaps. Run on an
# otherwise idle machine.
#
# Environment: PYTHON (default python), REPS, SAMPLES, CASES, LOUPE_PAPER_DATA.
# Written for bash 3.2 (macOS /bin/bash).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python}
REPS=${REPS:-1}
SAMPLES=${SAMPLES:-"kidney crc"}
CASES=${CASES:-"default region_1mm full"}
OUT="$HERE/results/image_benchmark_raw.tsv"
TMP=$(mktemp -d)
mkdir -p "$HERE/results"

if [ "$(uname)" = Darwin ]; then TIME="/usr/bin/time -l"; else TIME="/usr/bin/time -v"; fi

printf "sample\tcase\trep\tstatus\tload_s\twall_s\tpeak_footprint_bytes\tmax_rss_bytes\twidth\theight\tnative_width\tnative_height\tnative_um_per_px\n" > "$OUT"

field() {  # field <key> <RESULT line>
  echo "$2" | tr '\t' '\n' | awk -F= -v k="$1" '$1 == k {print $2}'
}

for rep in $(seq 1 "$REPS"); do
  echo "== rep $rep of $REPS"
  for s in $SAMPLES; do
    for c in $CASES; do
      $TIME "$PY" "$HERE/bench/bench_image.py" "$c" "$s" > "$TMP/out" 2> "$TMP/err"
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
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$s" "$c" "$rep" "$status" \
        "$(field elapsed "$res")" "$wall" "$peak" "$rss" "$(field width "$res")" "$(field height "$res")" \
        "$(field native_width "$res")" "$(field native_height "$res")" "$(field native_um_per_px "$res")" >> "$OUT"
      printf "  %-7s %-11s rep %s: status %s, %ss, peak %s\n" "$s" "$c" "$rep" "$status" \
        "$(field elapsed "$res")" "$peak"
      if [ "$status" != 0 ]; then
        echo "    --- last lines of stderr ---"; tail -5 "$TMP/err" | sed 's/^/    /'
      fi
    done
  done
done
rm -rf "$TMP"
"$PY" "$HERE/image_benchmark_render.py"
