#!/bin/bash
# How the two genomes of this dataset were made (run from this
# directory, with flucut, cutadapt and a python3 with edlib in the PATH;
# flucut 2985bd15 for the near genome's check).
set -euo pipefail
CODE=../../code
IRMA=/home/virology/users/jurre/software/irma-v1.4.0/flu-amd/IRMA
NEAR_READS=../public_sequencing_runs/readsets/SRR36760543/SRR36760543.fastq.gz

# far: A/Puerto Rico/8/1934 with the HA of an H5N1 virus of Cambodia
# (2013), downloaded from NCBI
"$CODE/benchmark/simulation/make-genome.sh" genomes/far

# near: an H5N1 virus of Cambodia sequenced in 2025, read from its run
# (recent GenBank records rarely reach the conserved termini; of 3000
# H5N1 HA records of 2024-2026 one did:
# benchmark/simulation/find_complete_genomes.py)
"$CODE/benchmark/simulation/genome-from-run.sh" "$NEAR_READS" SRR36760543 \
  genomes/near "$IRMA" 4
