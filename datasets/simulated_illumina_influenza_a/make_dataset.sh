#!/bin/bash
# Make this dataset: write samples.tsv (make_samples.py), simulate the
# Illumina read pairs of every sample (simulate_samples.py: `read-simulation
# simulate-illumina`, ReSeq with one thread, fixed seeds) and write
# readsets.yaml.
#
# Usage: make_dataset.sh [<data root>]
#   (data root: the root of the data tree, default $FLUCUT_DATA, else the
#   directory above the flucut repository; the reads go to
#   datasets/simulated_illumina_influenza_a/readsets/<sample>/, the genomes
#   are those of references/simulated_mixed_strains/ and
#   references/subtype_panel_genomes/, the error profile that of
#   references/simulated_illumina/; a sample already there is not made
#   again)
# `read-simulation` and `reseq` are on the PATH (environment of
# eval-tools/read-simulation).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${1:-${FLUCUT_DATA:-$(dirname "$repo")}}
name=simulated_illumina_influenza_a

python3 "$here/make_samples.py" > "$here/samples.tsv"
mkdir -p "$root/datasets/$name/readsets" "$root/scratch"
python3 "$here/simulate_samples.py" "$here/samples.tsv" "$root" a \
  "$root/references/simulated_illumina/SRR9678394.reseq"

strains=references/simulated_mixed_strains/genomes/
panel=references/subtype_panel_genomes/
cat > "$root/datasets/$name/readsets.yaml" <<YAML
# Simulated Illumina read pairs of influenza A genomes.
description: >
  Read pairs of the multisegment RT-PCR of 33 influenza A genomes, made by
  ReSeq. Each directory holds reads_1.fastq.gz, reads_2.fastq.gz and
  pairs.tsv.gz (the origin of every pair); a sample of one genome also
  amplicons.tsv.gz, amplicons.fasta, ends.tsv.gz, sites.tsv and
  genome.fasta. A mixture holds the pairs of two genomes in random order
  (pairs.tsv.gz has a last column, source: major or minor).
made:
  by: code/datasets/$name/make_dataset.sh
  from: $strains, $panel
  profile: references/simulated_illumina/SRR9678394.reseq
  samples: code/datasets/$name/samples.tsv
YAML
