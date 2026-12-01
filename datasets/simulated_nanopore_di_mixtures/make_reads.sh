#!/bin/bash
# Simulate the reads of the samples of samples.tsv: for each, the reads
# of the full genome and of its DI genome, simulated apart and mixed.
#
# Usage: make_reads.sh <simulation dir> <python> <jobs> [<sample>...]
#
# <simulation dir> holds simulate.py and mix_reads.py of flucut
# (benchmark/simulation/ of the repository; the stored reads were made
# with those of commit 1e359860, then benchmark/). Writes, beside this
# script, reads/<sample>.fastq.gz and read_truth/<sample>.tsv.gz (where
# each read comes from, written by mix_reads.py); a sample whose reads
# exist is skipped. Without samples: all of samples.tsv.
set -euo pipefail
sim=$(realpath "$1") py=$2 jobs=$3
shift 3
cd "$(dirname "$0")"
mkdir -p reads read_truth work
one() {
  local name=$1 row genome mixture variant segment full di seed w
  [ -s "reads/$name.fastq.gz" ] && return 0
  row=$(awk -F'\t' -v s="$name" '$1 == s' samples.tsv)
  IFS=$'\t' read -r _ genome mixture variant segment full di seed _ <<< "$row"
  w=work/$name
  rm -rf "$w"; mkdir -p "$w"
  "$py" -I "$sim/simulate.py" "genomes/$genome.full.fasta" "$w/full" \
    --reads-per-segment 0 --segment-reads "$segment:$full" --first-site \
    --seed "$seed" --read-prefix full_ > "$w/simulate.log" 2>&1
  parts=("$w/full")
  if [ "$di" -gt 0 ]; then
    "$py" -I "$sim/simulate.py" "genomes/$genome.$variant.fasta" "$w/di" \
      --reads-per-segment 0 --segment-reads "$segment:$di" --first-site \
      --seed "$((seed + 1))" --read-prefix di_ >> "$w/simulate.log" 2>&1
    parts+=("$w/di")
  fi
  "$py" -I "$sim/mix_reads.py" "$w/mixed" "$seed" "${parts[@]}" \
    >> "$w/simulate.log" 2>&1
  mv "$w/mixed/truth.tsv.gz" "read_truth/$name.tsv.gz"
  mv "$w/mixed/reads.fastq.gz" "reads/$name.fastq.gz"
  rm -rf "$w"
}
export -f one
export sim py
if [ $# -eq 0 ]; then set -- $(tail -n +2 samples.tsv | cut -f1); fi
printf '%s\n' "$@" | xargs -P "$jobs" -I{} bash -c 'one {}'
rmdir work 2> /dev/null || true
