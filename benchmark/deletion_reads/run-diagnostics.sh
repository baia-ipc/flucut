#!/bin/bash
# Run a flucut built with the junction diagnostics (build-diagnostics.sh)
# on every sample of a dataset, keeping the diagnostic lines and flucut's
# summaries, not the reads.
#
# Usage: run-diagnostics.sh <flucut> <samples.tsv> <outdir> [jobs]
#
# <samples.tsv>: datasets/<dataset>/samples.tsv (columns sample,
# reads_1: a FASTQ file or a directory of them). For each sample:
# <outdir>/<sample>/junctions.tsv.gz (the diagnostic lines, with a
# header), summary.tsv and flucut_summary.json. A sample whose
# junctions.tsv.gz exists is skipped.
set -euo pipefail
HEADER=$(printf '%s\t' read part reference category template_len \
  distance gap differences aligned found left_to right_from | sed 's/\t$//')
flucut=$1 samples=$2 out=$3 jobs=${4:-6}
mkdir -p "$out"
export flucut out HEADER
one() {
  sample=$1 reads=$2
  dest=$out/$sample
  [ -s "$dest/junctions.tsv.gz" ] && return 0
  mkdir -p "$dest"
  tmp=$(mktemp -d "${TMPDIR:-/tmp}/jdiag.XXXXXX")
  {
    printf '%s\n' "$HEADER"
    "$flucut" -j 4 -o "$tmp/out" "$reads" 2>&1 >/dev/null |
      awk -F'\t' -v OFS='\t' '$1 == "JDIAG" {$1 = ""; sub(/^\t/, ""); print}'
  } | gzip -c > "$dest/junctions.tsv.gz.part"
  cp "$tmp/out/summary.tsv" "$tmp/out/flucut_summary.json" "$dest/"
  rm -rf "$tmp"
  mv "$dest/junctions.tsv.gz.part" "$dest/junctions.tsv.gz"
  echo "$sample"
}
export -f one
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
            {print $c["sample"] "\t" $c["reads_1"]}' "$samples" |
  while IFS=$'\t' read -r s r; do printf '%s\0%s\0' "$s" "$r"; done |
  xargs -0 -n 2 -P "$jobs" bash -c 'one "$1" "$2"' _
