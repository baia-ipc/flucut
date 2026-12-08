#!/bin/bash
# The messages of `flucut -D` of each build, which name every reference a
# marker is not read from, on the first 100 reads of one read file.
#
# Usage: list_anchors.sh <reads> <dir> <build>=<flucut> ...
#
# Writes <dir>/<build>.log for each build.

set -euo pipefail
reads=$1 dir=$2
shift 2
mkdir -p "$dir"
sample=$dir/first_reads.fastq
{ zcat -f "$reads" || true; } | head -n 400 > "$sample"
for b in "$@"; do
  rm -rf "$dir/out"
  "${b#*=}" -D -j 1 -o "$dir/out" "$sample" > "$dir/${b%%=*}.log" 2>&1 ||
    echo "flucut -D failed: ${b%%=*}" >&2
done
rm -rf "$dir/out" "$sample"
