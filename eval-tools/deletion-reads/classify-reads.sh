#!/bin/bash
# Run a flucut built with the junction diagnostics (build-diagnostics.sh)
# on one FASTQ file, and keep what the rules are scored from:
#
#   <dest>/classes.tsv.gz    read, flucut's category (from the tags of
#                            the reads written; a read split at an
#                            internal primer match has one row per part)
#   <dest>/junctions.tsv.gz  the diagnostic lines, with a header
#   <dest>/flucut_summary.tsv
#
# Usage: classify-reads.sh <flucut> <reads.fastq.gz> <dest> [threads]
set -euo pipefail
HEADER=$(printf '%s\t' read part reference category template_len \
  distance gap differences aligned found left_to right_from | sed 's/\t$//')
flucut=$1 reads=$2 dest=$3 threads=${4:-2}
mkdir -p "$dest"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/classify.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
"$flucut" -j "$threads" --deletions keep -o "$tmp/flucut" "$reads" \
  2> "$tmp/stderr" > /dev/null
{ printf '%s\n' "$HEADER"
  awk -F'\t' -v OFS='\t' '$1 == "JDIAG" {$1 = ""; sub(/^\t/, ""); print}' \
    "$tmp/stderr"; } | gzip -c > "$dest/junctions.tsv.gz"
cp "$tmp/flucut/summary.tsv" "$dest/flucut_summary.tsv"
out=$(ls "$tmp"/flucut/*.fastq.gz)
{ printf 'read\tcategory\n'
  zcat "$out" | awk 'NR % 4 == 1 {
    name = substr($1, 2); sub(/_[0-9]+$/, "", name); c = ""
    for (i = 2; i <= NF; i++) if ($i ~ /^ct:Z:/) c = substr($i, 6)
    print name "\t" c }'; } | gzip -c > "$dest/classes.tsv.gz.part"
mv "$dest/classes.tsv.gz.part" "$dest/classes.tsv.gz"
