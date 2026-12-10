#!/bin/bash
# Wall time of flucut builds on the same inputs, the builds taking turns,
# so that a change of the load of the machine falls on all of them.
#
# Usage: time_builds.sh <inputs.tsv> <rounds> <timings.tsv> <build>=<flucut> ...
#
# <inputs.tsv>: input, reads_1, reads_2, options (no header; "-" for
# empty), paths from the root of the data tree, where it is run (DATA_ROOT).
# Each round runs every input with every build, in turn (the order of the
# builds reversed in every second round), with THREADS threads; the reads
# written are deleted after each run. Appends to <timings.tsv>: round,
# input, build, seconds, load (the one-minute load average before the
# run), host.

set -euo pipefail
inputs=$(realpath "$1") rounds=$2 table=$(realpath -m "$3")
shift 3
builds=("$@")
THREADS=${THREADS:-4}
work=$(dirname "$table")/timing_work
mkdir -p "$work"
[ -s "$table" ] ||
  echo -e "round\tinput\tbuild\tseconds\tload\thost" > "$table"
cd "${DATA_ROOT:?set DATA_ROOT, the root of the data tree}"
for ((r = 1; r <= rounds; r++)); do
  order=("${builds[@]}")
  if ((r % 2 == 0)); then
    order=()
    for ((i = ${#builds[@]} - 1; i >= 0; i--)); do order+=("${builds[i]}"); done
  fi
  while IFS=$'\t' read -r input reads_1 reads_2 options; do
    [ "$reads_2" != - ] || reads_2=
    [ "$options" != - ] || options=
    for b in "${order[@]}"; do
      load=$(cut -d' ' -f1 /proc/loadavg)
      rm -rf "$work/out"
      start=$(date +%s.%N)
      # shellcheck disable=SC2086
      "${b#*=}" -j "$THREADS" -o "$work/out" -L "$work/out.log" $options \
        "$reads_1" ${reads_2:+"$reads_2"} > /dev/null 2>&1
      end=$(date +%s.%N)
      secs=$(echo "$end - $start" | bc)
      echo -e "$r\t$input\t${b%%=*}\t$secs\t$load\t$(hostname -s)" \
        >> "$table"
    done
  done < "$inputs"
done
rm -rf "$work"
