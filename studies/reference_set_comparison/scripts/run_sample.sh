#!/bin/bash
# flucut on one sample with each reference set (called by run.sh).
#
# Usage: run_sample.sh <sample>
#
# Needs OUT, FLUCUT, THREADS and DATA_ROOT (relative reference paths of
# settings.yaml are read from the root of the data tree), and
# $OUT/work/runs.tsv and $OUT/work/sets.tsv. The result of a run is
# $OUT/work/flucut/<set>/<sample>/flucut_summary.json and
# $OUT/work/flucut/<set>/<sample>.log (the trimmed reads are not kept).
# A run that has finished is not repeated. A set for other viruses than
# the one the first set found is not run on that sample.

set -euo pipefail
sample=$1
IFS=$'\t' read -r _ reads_1 reads_2 options < <(
  awk -F'\t' -v s="$sample" '$1 == s' "$OUT/work/runs.tsv")
[ "$reads_2" != - ] || reads_2=
[ "$options" != - ] || options=
[ -s "$reads_1" ] || { echo "no reads $reads_1" >&2; exit 1; }
cd "$DATA_ROOT"

allowed() {  # allowed <viruses of the set> <virus found, or empty>
  [ -z "$2" ] || [ "$2" = - ] || [[ " $1 " == *" any "* ]] ||
    [[ " $1 " == *" $2 "* ]]
}

found=
first=1
while IFS=$'\t' read -r name option viruses; do
  [ "$option" != - ] || option=
  out=$OUT/work/flucut/$name/$sample
  summary=$out/flucut_summary.json
  if [ -z "$first" ] && ! allowed "$viruses" "$found"; then continue; fi
  if ! grep -Eqs '"running": ?false' "$summary"; then
    rm -rf "$out" "$out.partial"
    mkdir -p "$out.partial"
    # shellcheck disable=SC2086
    "$FLUCUT" -j "$THREADS" -o "$out.partial" -L "$out.log" $options \
      $option "$reads_1" ${reads_2:+"$reads_2"} > /dev/null 2>&1 ||
      echo "flucut failed: $sample, set $name" >&2
    find "$out.partial" -type f ! -name flucut_summary.json -delete
    mv "$out.partial" "$out"
  fi
  if [ -n "$first" ]; then
    found=$("$PYTHON" "$STUDY_DIR/scripts/summary_fields.py" virus \
      "$summary" 2> /dev/null || echo -)
    first=
  fi
done < "$OUT/work/sets.tsv"
