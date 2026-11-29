#!/bin/bash
# The arms of the DI simulation (the evaluation
# studies/consensus_by_deletion_handling on the dataset
# simulated_nanopore_di_mixtures: flucut --deletions keep and cut, IRMA
# on arms A to D, the correction E, the scores against the truth) for
# some of its samples, with another flucut, into a folder of their own.
#
# Usage: run-dip-simulation-arms.sh <flucut> <dataset.yaml> <outdir>
#            <jobs> <sample>...
#
# <dataset.yaml>: the dataset file of simulated_nanopore_di_mixtures.
# Output, in <outdir>: dataset/ (the dataset of the samples given: its
# file and samples.tsv with absolute paths) and run/ (the output of the
# evaluation: run/results/samples/<sample>/ the outputs of each arm,
# run/results/tables/scores.tsv, positions.tsv, scores_summary.tsv,
# run/run_info/ the flucut used and its checksum).
set -euo pipefail
flucut=$(realpath "$1") dataset=$(realpath "$2") out=$3 jobs=$4
shift 4
repo=$(cd "$(dirname "$0")/../.." && pwd)
dir=$(dirname "$dataset")
mkdir -p "$out/dataset"
out=$(realpath "$out")
# the dataset file with its paths made absolute, and the samples given
sed -e "s#^\(  truth_genomes: \)\([^/].*\)#\1$dir/\2#" \
    -e "s#^samples: .*#samples: samples.tsv#" "$dataset" \
  > "$out/dataset/dataset.yaml"
awk -F'\t' -v OFS='\t' -v d="$dir" -v keep="$*" '
  BEGIN { n = split(keep, k, " "); for (i = 1; i <= n; i++) want[k[i]] = 1 }
  NR == 1 { for (i = 1; i <= NF; i++) if ($i ~ /^reads_1$|_path$/) p[i] = 1
            print; next }
  $1 in want { for (i in p) if ($i !~ /^\//) $i = d "/" $i; print }' \
  "$dir/samples.tsv" > "$out/dataset/samples.tsv"
[ "$(tail -n +2 "$out/dataset/samples.tsv" | wc -l)" -eq $# ] || {
  echo "not every sample given is in $dir/samples.tsv" >&2; exit 1; }
FLUCUT=$flucut JOBS=$jobs THREADS=2 nice -n 19 \
  "$repo/studies/consensus_by_deletion_handling/run.sh" \
  "$out/dataset/dataset.yaml" "$out/run" trim assemble correct truth
