#!/bin/bash
# Make this dataset: download the genome (make-genome.sh of read-simulation)
# and simulate its reads at each mean error rate, and at 4% with joined
# amplicons, with `read-simulation simulate` (default seed, 400 reads per
# segment); write samples.tsv.
#
# Usage: make_dataset.sh [<data root>]
#   (data root: the root of the data tree, default $FLUCUT_DATA, else the
#   directory above the flucut repository; the genome goes to
#   references/simulated_error_rates/genomes/, the reads to
#   datasets/simulated_error_rates/readsets/<sample>/; what is already
#   there is not made again)
# `read-simulation` is on the PATH (environment of
# eval-tools/read-simulation).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${1:-${FLUCUT_DATA:-$(dirname "$repo")}}
name=simulated_error_rates
genomes=$root/references/$name/genomes
readsets=datasets/$name/readsets

[ -s "$genomes/genome.fasta" ] ||
  bash "$repo/eval-tools/read-simulation/make-genome.sh" "$genomes"
simulate() {  # <sample> <options>...
  local sample=$1
  shift
  [ -s "$root/$readsets/$sample/truth.tsv.gz" ] ||
    read-simulation simulate "$genomes/genome.fasta" \
      "$root/$readsets/$sample" "$@" > /dev/null
}
mkdir -p "$root/$readsets"
# samples.tsv is written to a temporary file and moved over at the end, so
# that a failed simulation leaves the table as it was
tmp=$(mktemp "$here/samples.tsv.XXXXXX")
trap 'rm -f "$tmp"' EXIT
{
  echo -e "sample\terror_rate\tjoined_share\treads_1\ttruth"
  for rate in 0.01 0.02 0.04 0.08 0.12; do
    simulate "error_$rate" --error-rate "$rate"
    echo -e "error_$rate\t$rate\t0\t"\
"$readsets/error_$rate/reads.fastq.gz\t$readsets/error_$rate"
  done
  simulate joined_error_0.04 --error-rate 0.04 --joined-share 0.05
  echo -e "joined_error_0.04\t0.04\t0.05\t"\
"$readsets/joined_error_0.04/reads.fastq.gz\t$readsets/joined_error_0.04"
} > "$tmp"
chmod 644 "$tmp"
mv "$tmp" "$here/samples.tsv"
