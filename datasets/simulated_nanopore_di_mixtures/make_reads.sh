#!/bin/bash
# Simulate the reads of the samples of samples.tsv: for each, the reads
# of the full genome and of its DI genome, simulated apart with
# `read-simulation simulate` and mixed with `read-simulation mix`.
#
# Usage: make_reads.sh <jobs> [<sample>...]
#   (the data root is $FLUCUT_DATA, else the directory above the flucut
#   repository; the genomes are read from
#   references/simulated_nanopore_di_mixtures/genomes/, and
#   datasets/simulated_nanopore_di_mixtures/readsets/<sample>/ gets
#   reads.fastq.gz and truth.tsv.gz, where each read comes from; a sample
#   whose reads exist is skipped. Without samples: all of samples.tsv.)
# `read-simulation` is on the PATH (environment of
# eval-tools/read-simulation).
set -euo pipefail
jobs=$1
shift
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
export root=${FLUCUT_DATA:-$(dirname "$repo")}
export name=simulated_nanopore_di_mixtures
export samples=$here/samples.tsv
export genomes=$root/references/$name/genomes
export readsets=$root/datasets/$name/readsets
mkdir -p "$readsets"
one() {  # (w, the work directory, is not local: the trap removes it)
  local sample=$1 row genome mixture variant segment full di seed
  [ -s "$readsets/$sample/reads.fastq.gz" ] && return 0
  row=$(awk -F'\t' -v s="$sample" '$1 == s' "$samples")
  [ -n "$row" ] || { echo "no sample $sample in samples.tsv" >&2; return 1; }
  IFS=$'\t' read -r _ genome mixture variant segment full di seed _ <<< "$row"
  w=$(mktemp -d "$readsets/.work.XXXXXX")
  trap 'rm -rf "$w"' EXIT
  read-simulation simulate "$genomes/$genome.full.fasta" "$w/full" \
    --reads-per-segment 0 --segment-reads "$segment:$full" --first-site \
    --seed "$seed" --read-prefix full_ > "$w/simulate.log" 2>&1
  parts=("$w/full")
  if [ "$di" -gt 0 ]; then
    read-simulation simulate "$genomes/$genome.$variant.fasta" "$w/di" \
      --reads-per-segment 0 --segment-reads "$segment:$di" --first-site \
      --seed "$((seed + 1))" --read-prefix di_ >> "$w/simulate.log" 2>&1
    parts+=("$w/di")
  fi
  read-simulation mix "$w/mixed" "$seed" "${parts[@]}" \
    >> "$w/simulate.log" 2>&1
  mkdir -p "$readsets/$sample"
  mv "$w/mixed/truth.tsv.gz" "$readsets/$sample/truth.tsv.gz"
  mv "$w/mixed/reads.fastq.gz" "$readsets/$sample/reads.fastq.gz"
}
export -f one
if [ $# -eq 0 ]; then set -- $(tail -n +2 "$samples" | cut -f1); fi
printf '%s\n' "$@" |
  xargs -P "$jobs" -I{} bash -c 'set -euo pipefail; one {}'
