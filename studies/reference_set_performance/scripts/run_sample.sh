#!/bin/bash
# flucut on one sample with each reference set (called by run.sh).
#
# Usage: run_sample.sh <sample>
#
# Needs OUT, FLUCUT, THREADS, DATA_ROOT (relative paths of settings.yaml
# are read from the root of the data tree) and $OUT/work/runs.tsv
# (sample, reads_1, reads_2, options) and $OUT/work/sets.tsv (name,
# option). The result of a run is $OUT/work/flucut/<set>/<sample>/; the
# trimmed reads are kept when KEEP_READS is 1 (they hold the origin flucut
# gives each read end), else deleted. A run that has finished is not
# repeated; a sample another run.sh is working on (its .partial folder
# exists) is left to it.

set -euo pipefail
sample=$1
IFS=$'\t' read -r _ reads_1 reads_2 options < <(
  awk -F'\t' -v s="$sample" '$1 == s' "$OUT/work/runs.tsv")
[ "$reads_2" != - ] || reads_2=
[ "$options" != - ] || options=
[ -s "$reads_1" ] || { echo "no reads $reads_1" >&2; exit 1; }
cd "$DATA_ROOT"

while IFS=$'\t' read -r name option; do
  [ "$option" != - ] || option=
  out=$OUT/work/flucut/$name/$sample
  if grep -Eqs '"running": ?false' "$out/flucut_summary.json"; then
    continue
  fi
  # another run.sh working on the same samples (REVERSE=1) has the sample
  # while its .partial folder exists
  rm -rf "$out"
  mkdir -p "$(dirname "$out")"
  mkdir "$out.partial" 2> /dev/null || continue
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out.partial" -L "$out.log" $options \
    $option "$reads_1" ${reads_2:+"$reads_2"} > /dev/null 2>&1 ||
    echo "flucut failed: $sample, set $name" >&2
  if [ "${KEEP_READS:-0}" != 1 ]; then
    find "$out.partial" -type f ! -name flucut_summary.json -delete
  else
    rm -f "$out.partial"/*.html
  fi
  mv "$out.partial" "$out"
done < "$OUT/work/sets.tsv"
