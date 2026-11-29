#!/bin/bash
# Run a flucut built with the junction diagnostics (build-diagnostics.sh)
# on every sample of a dataset, keeping the diagnostic lines and flucut's
# summaries, not the reads.
#
# Usage: run-diagnostics.sh <flucut> <samples.tsv> <outdir> [jobs]
#
# <samples.tsv>: datasets/<dataset>/samples.tsv (columns sample,
# reads_1: a FASTQ file or a directory of them; optional reads_2 and
# flucut_options, for paired Illumina runs; a relative reads path is
# relative to the directory of samples.tsv). For each sample:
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
  sample=$1 reads=$2 reads2=$3 options=$4
  [ "$reads2" != - ] || reads2=
  [ "$options" != - ] || options=
  dest=$out/$sample
  [ -s "$dest/junctions.tsv.gz" ] && return 0
  mkdir -p "$dest"
  tmp=$(mktemp -d "${TMPDIR:-/tmp}/jdiag.XXXXXX")
  {
    printf '%s\n' "$HEADER"
    "$flucut" -j 4 $options -o "$tmp/out" "$reads" ${reads2:+"$reads2"} \
      2>&1 >/dev/null |
      awk -F'\t' -v OFS='\t' '$1 == "JDIAG" {$1 = ""; sub(/^\t/, ""); print}'
  } | gzip -c > "$dest/junctions.tsv.gz.part"
  cp "$tmp/out/summary.tsv" "$tmp/out/flucut_summary.json" "$dest/"
  rm -rf "$tmp"
  mv "$dest/junctions.tsv.gz.part" "$dest/junctions.tsv.gz"
  echo "$sample"
}
export -f one
here=$(cd "$(dirname "$samples")" && pwd)
export here
awk -F'\t' -v here="$here" '
  function path(p) {return (p == "" || p == "-" || p ~ /^\//) ? p : here "/" p}
  NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
  {r2 = ("reads_2" in c && $c["reads_2"] != "") ? path($c["reads_2"]) : "-"
   o = ("flucut_options" in c && $c["flucut_options"] != "") ?
       $c["flucut_options"] : "-"
   print $c["sample"] "\t" path($c["reads_1"]) "\t" r2 "\t" o}' "$samples" |
  while IFS=$'\t' read -r s r r2 o; do
    printf '%s\0%s\0%s\0%s\0' "$s" "$r" "$r2" "$o"
  done |
  xargs -0 -n 4 -P "$jobs" bash -c 'one "$1" "$2" "$3" "$4"' _
