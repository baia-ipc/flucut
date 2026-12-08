#!/bin/bash
# Make this dataset: the genomes (make_genomes.py), the samples tables
# (make_samples.py: samples.tsv for flucut's built-in references,
# samples_irma_panel.tsv for the IRMA seed panel), the Illumina read pairs
# of every sample (simulate_samples.py of simulated_illumina_influenza_a:
# `read-simulation simulate-illumina`, ReSeq with one thread, fixed seeds)
# and readsets.yaml.
#
# Usage: make_dataset.sh [<data root>]
#   (data root: the root of the data tree, default $FLUCUT_DATA, else the
#   directory above the flucut repository; the genomes go to
#   references/simulated_illumina_circulating_strains/genomes/, the reads
#   to datasets/simulated_illumina_circulating_strains/readsets/<sample>/;
#   the IRMA consensus of the two runs of genomes.tsv is read from
#   processed/IRMA/raw/public_runs/; a sample already there is not made
#   again)
# `read-simulation` and `reseq` are on the PATH (environment of
# eval-tools/read-simulation); the Python of the studies environment (with
# edlib) makes the genomes: STUDIES_PYTHON, default
# <data root>/.conda/studies/bin/python.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${1:-${FLUCUT_DATA:-$(dirname "$repo")}}
name=simulated_illumina_circulating_strains
python=${STUDIES_PYTHON:-$root/.conda/studies/bin/python}
panel=references/irma_seed_panel/irma-flu-references.fasta

"$python" "$here/make_genomes.py" "$here/genomes.tsv" "$root" \
  "$root/references/flucut_builtin_references/flu-ab-references-v4-v1.fasta"
python3 "$here/make_samples.py" > "$here/samples.tsv"
python3 "$here/make_samples.py" "-p illumina -r $panel" \
  > "$here/samples_irma_panel.tsv"
mkdir -p "$root/datasets/$name/readsets" "$root/scratch"
python3 "$here/../simulated_illumina_influenza_a/simulate_samples.py" \
  "$here/samples.tsv" "$root" a \
  "$root/references/simulated_illumina/SRR9678394.reseq"

cat > "$root/datasets/$name/readsets.yaml" <<YAML
# Simulated Illumina read pairs of three influenza A genomes of 2025.
description: >
  Read pairs of the multisegment RT-PCR of an H5N1, an H1N1pdm and an H3N2
  genome, made by ReSeq. Each directory holds reads_1.fastq.gz,
  reads_2.fastq.gz, pairs.tsv.gz (the origin of every pair),
  amplicons.tsv.gz, amplicons.fasta, ends.tsv.gz, sites.tsv and
  genome.fasta.
made:
  by: code/datasets/$name/make_dataset.sh
  from: references/$name/genomes/
  profile: references/simulated_illumina/SRR9678394.reseq
  samples: code/datasets/$name/samples.tsv
YAML
