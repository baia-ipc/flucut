#!/bin/bash
# Make this dataset: download the genomes of genomes.tsv and simulate the
# reads of every genome, error rate, wrong-pair share and seed with the
# simulator of the flucut repository; write samples.tsv.
#
# Usage: make_dataset.sh <flucut repository> [<output dir>]
#   (default output: the directory of this script; a genome or a
#   simulation already there is not made again)
# The Python is STUDIES_PYTHON, or the environment of code/studies.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$1" && pwd)
out=${2:-$here}
python=${STUDIES_PYTHON:-$(dirname "$repo")/.conda/studies/bin/python}
sim=$repo/benchmark/simulation

# the simulations: reads per segment, mean error rates, the share of the
# amplicons primed by the pair of other segments, the share of the HA
# reads started at the internal priming site, and the seeds
READS_PER_SEGMENT=400
ERROR_RATES="0.01 0.04 0.08"
WRONG_PAIR_SHARES="0 0.3"
INTERNAL_SHARE=0.3
SEEDS="1 2 3 4 5"

mkdir -p "$out/genomes" "$out/reads"
"$python" -I "$sim/fetch_genomes.py" --virus b "$here/genomes.tsv" \
  "$out/genomes"

samples=$out/samples.tsv
echo -e "sample\tgenome\tstrain\tlineage\terror_rate\t"\
"wrong_pair_share\tseed\treads_1\ttruth" \
  > "$samples"
tail -n +2 "$here/genomes.tsv" |
  while IFS=$'\t' read -r genome strain lineage _; do
    for rate in $ERROR_RATES; do
      for wrong in $WRONG_PAIR_SHARES; do
        for seed in $SEEDS; do
          name=${genome}_e${rate}_w${wrong}_s${seed}
          if [ ! -s "$out/reads/$name/truth.tsv.gz" ]; then
            "$python" -I "$sim/simulate.py" --virus b \
              --reads-per-segment "$READS_PER_SEGMENT" --error-rate "$rate" \
              --wrong-pair-share "$wrong" --internal-share "$INTERNAL_SHARE" \
              --first-site --seed "$seed" "$out/genomes/$genome.fasta" \
              "$out/reads/$name" > /dev/null
          fi
          echo -e "$name\t$genome\t$strain\t$lineage\t$rate\t$wrong\t$seed\t"\
"reads/$name/reads.fastq.gz\treads/$name"
        done
      done
    done
  done >> "$samples"
