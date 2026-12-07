#!/bin/bash
# Make this dataset: write samples.tsv (make_samples.py), simulate the
# Illumina read pairs of every sample (`read-simulation simulate-illumina
# --virus b`, ReSeq with one thread, fixed seeds; the script is that of
# simulated_illumina_influenza_a) and write readsets.yaml.
#
# Usage: make_dataset.sh [<data root>]
#   (data root: the root of the data tree, default $FLUCUT_DATA, else the
#   directory above the flucut repository; the reads go to
#   datasets/simulated_illumina_influenza_b/readsets/<sample>/, the genomes
#   are those of references/simulated_influenza_b/genomes/, the error
#   profile that of references/simulated_illumina/; a sample already there
#   is not made again)
# `read-simulation` and `reseq` are on the PATH (environment of
# eval-tools/read-simulation).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${1:-${FLUCUT_DATA:-$(dirname "$repo")}}
name=simulated_illumina_influenza_b

python3 "$here/make_samples.py" > "$here/samples.tsv"
mkdir -p "$root/datasets/$name/readsets" "$root/scratch"
python3 "$repo/datasets/simulated_illumina_influenza_a/simulate_samples.py" \
  "$here/samples.tsv" "$root" b \
  "$root/references/simulated_illumina/SRR9678394.reseq"

cat > "$root/datasets/$name/readsets.yaml" <<YAML
# Simulated Illumina read pairs of influenza B genomes.
description: >
  Read pairs of the multisegment RT-PCR of three influenza B genomes, made
  by ReSeq. Each directory holds reads_1.fastq.gz, reads_2.fastq.gz,
  pairs.tsv.gz (the origin of every pair), amplicons.tsv.gz,
  amplicons.fasta, ends.tsv.gz, sites.tsv and genome.fasta.
made:
  by: code/datasets/$name/make_dataset.sh
  from: references/simulated_influenza_b/genomes/
  profile: references/simulated_illumina/SRR9678394.reseq
  samples: code/datasets/$name/samples.tsv
YAML
