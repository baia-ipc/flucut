#!/bin/bash
# Make this dataset: download the genomes of genomes.tsv and simulate the
# reads of every genome, error rate, wrong-pair share and seed with
# `read-simulation simulate`; write samples.tsv.
#
# Usage: make_dataset.sh [<data root>]
#   (data root: the root of the data tree, default $FLUCUT_DATA, else the
#   directory above the flucut repository; the genomes go to
#   references/simulated_influenza_b/genomes/, the reads to
#   datasets/simulated_influenza_b/readsets/<sample>/; a genome or a
#   simulation already there is not made again)
# `read-simulation` is on the PATH (environment of
# eval-tools/read-simulation).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${1:-${FLUCUT_DATA:-$(dirname "$repo")}}
name=simulated_influenza_b
genomes=$root/references/$name/genomes
readsets=datasets/$name/readsets

# the simulations: reads per segment, mean error rates, the share of the
# amplicons primed by the pair of other segments, the share of the HA
# reads started at the internal priming site, and the seeds
READS_PER_SEGMENT=400
ERROR_RATES="0.01 0.04 0.08"
WRONG_PAIR_SHARES="0 0.3"
INTERNAL_SHARE=0.3
SEEDS="1 2 3 4 5"

mkdir -p "$genomes" "$root/$readsets"
read-simulation make-genome-set --virus b "$here/genomes.tsv" "$genomes"

# samples.tsv is written to a temporary file and moved over at the end, so
# that a failed simulation leaves the table as it was
samples=$here/samples.tsv
tmp=$(mktemp "$samples.XXXXXX")
trap 'rm -f "$tmp"' EXIT
echo -e "sample\tgenome\tstrain\tlineage\terror_rate\t"\
"wrong_pair_share\tseed\treads_1\ttruth" \
  > "$tmp"
tail -n +2 "$here/genomes.tsv" |
  while IFS=$'\t' read -r genome strain lineage _; do
    for rate in $ERROR_RATES; do
      for wrong in $WRONG_PAIR_SHARES; do
        for seed in $SEEDS; do
          sample=${genome}_e${rate}_w${wrong}_s${seed}
          if [ ! -s "$root/$readsets/$sample/truth.tsv.gz" ]; then
            read-simulation simulate --virus b \
              --reads-per-segment "$READS_PER_SEGMENT" --error-rate "$rate" \
              --wrong-pair-share "$wrong" --internal-share "$INTERNAL_SHARE" \
              --first-site --seed "$seed" "$genomes/$genome.fasta" \
              "$root/$readsets/$sample" > /dev/null
          fi
          echo -e "$sample\t$genome\t$strain\t$lineage\t$rate\t$wrong\t$seed\t"\
"$readsets/$sample/reads.fastq.gz\t$readsets/$sample"
        done
      done
    done
  done >> "$tmp"
chmod 644 "$tmp"
mv "$tmp" "$samples"
