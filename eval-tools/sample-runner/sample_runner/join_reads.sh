#!/bin/bash
# Write the reads of one barcode as a single gzipped FASTQ.
# Usage: join_reads.sh <source> <path> <output.fastq.gz>
#   source minknow_fastq_pass: <path> is a fastq_pass/barcodeNN folder;
#          its files are joined in the order of their batch number
#          (the same reads, byte for byte, as a plain concatenation).
#   source porechop, fastq: <path> is one FASTQ file (a per-barcode file
#          written by Porechop; one file of a read pair).
# Gzipped inputs are concatenated as they are; plain FASTQ is compressed.
set -euo pipefail
source=$1 path=$2 out=$3
tmp=$out.part
mkdir -p "$(dirname "$out")"
: > "$tmp"
add() {
  case "$1" in
    *.gz) cat "$1" >> "$tmp" ;;
    *) gzip -c -1 "$1" >> "$tmp" ;;
  esac
}
case "$source" in
  minknow_fastq_pass)
    n=0
    while IFS= read -r f; do add "$f"; n=$((n + 1)); done < <(
      find "$path" -maxdepth 1 -type f \
        \( -name '*.fastq.gz' -o -name '*.fastq' -o -name '*.fq.gz' \) |
      sort -V)
    echo "joined $n files of $path"
    ;;
  porechop|fastq)
    add "$path"
    echo "copied $path"
    ;;
  *) echo "unknown read source: $source" >&2; exit 1 ;;
esac
mv "$tmp" "$out"
