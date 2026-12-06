#!/bin/bash
# Make the two genomes of this dataset: the far genome (downloaded from
# NCBI by make-genome.sh of read-simulation) and the near genome (read
# from the reads of SRR36760543 by genome-from-run.sh of read-simulation).
#
# Usage: make_genomes.sh <IRMA> [<data root>]
#   (<IRMA>: the IRMA executable; data root: the root of the data tree,
#   default $FLUCUT_DATA, else the directory above the flucut repository;
#   the genomes go to references/simulated_far_near_genomes/{far,near}/,
#   the reads of the run are read from datasets/public_runs/readsets/;
#   a genome already there is not made again)
# flucut, cutadapt and a python3 with edlib are on the PATH (the
# environment of eval-tools/read-simulation, for edlib).
set -euo pipefail
irma=$1
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
root=${2:-${FLUCUT_DATA:-$(dirname "$repo")}}
tools=$repo/eval-tools/read-simulation
genomes=$root/references/simulated_far_near_genomes
reads=$root/datasets/public_runs/readsets/SRR36760543/SRR36760543.fastq.gz

# far: A/Puerto Rico/8/1934 with the HA of an H5N1 virus of Cambodia
# (2013), downloaded from NCBI
[ -s "$genomes/far/genome.fasta" ] ||
  bash "$tools/make-genome.sh" "$genomes/far"

# near: an H5N1 virus of Cambodia sequenced in 2025, read from its run
# (recent GenBank records rarely reach the conserved termini; of 3000
# H5N1 HA records of 2024-2026 one did: `read-simulation find-genomes`)
[ -s "$genomes/near/genome.fasta" ] ||
  bash "$tools/genome-from-run.sh" "$reads" SRR36760543 "$genomes/near" \
    "$irma" 4
