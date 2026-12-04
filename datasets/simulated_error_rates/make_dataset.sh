#!/bin/bash
# Make this dataset: download the genome (benchmark/simulation/
# make-genome.sh) and simulate its reads at each mean error rate, and at
# 4% with joined amplicons, with the simulator of the flucut repository
# (default seed, 400 reads per segment).
#
# Usage: make_dataset.sh <flucut repository> [<output dir>]
#   (default output: the directory of this script; what is already there
#   is not made again)
# The Python is STUDIES_PYTHON, or the environment of code/studies.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$1" && pwd)
out=${2:-$here}
python=${STUDIES_PYTHON:-$(dirname "$repo")/.conda/studies/bin/python}
sim=$repo/benchmark/simulation

[ -s "$out/genome/genome.fasta" ] ||
  bash "$sim/make-genome.sh" "$out/genome"
genome=$out/genome/genome.fasta
simulate() {  # <name> <options>...
  local name=$1
  shift
  [ -s "$out/reads/$name/truth.tsv.gz" ] ||
    "$python" -I "$sim/simulate.py" "$genome" "$out/reads/$name" "$@" \
      > /dev/null
}
mkdir -p "$out/reads"
{
  echo -e "sample\terror_rate\tjoined_share\treads_1\ttruth"
  for rate in 0.01 0.02 0.04 0.08 0.12; do
    simulate "error_$rate" --error-rate "$rate"
    echo -e "error_$rate\t$rate\t0\t"\
"reads/error_$rate/reads.fastq.gz\treads/error_$rate"
  done
  simulate joined_error_0.04 --error-rate 0.04 --joined-share 0.05
  echo -e "joined_error_0.04\t0.04\t0.05\t"\
"reads/joined_error_0.04/reads.fastq.gz\treads/joined_error_0.04"
} > "$out/samples.tsv"
