#!/bin/bash
# The four public runs: every command that was run. One run at a time
# (the trimming of each is timed first, on the 4 processors of
# MEASURE_CPUS, with nothing else running), then IRMA on its reads, 4
# assemblies at a time with 4 cores each.
set -euo pipefail
cd "$(dirname "$0")"
. ./env.sh
B=/home/baia/prj/flucut/code/benchmark
export MEASURE_CPUS=${MEASURE_CPUS:-28-31} IRMA_JOBS=4 NSLOTS=4
export REFERENCES=$PWD/reads/h5n1_complete_segments/QB222556-QB222563.fasta
P=public_runs
mkdir -p $P logs
nano() {  # <run> <first accession number of the 8 segments (PZ...)>
  local acc=$(seq -f "PZ%.0f.1" -s, $2 $(($2 + 7)))
  bash $B/run-real-nanopore.sh $1 $acc $P/$1 reads/$1 > logs/public_$1.log 2>&1
}
nano SRR36760543 239631
nano SRR36760506 239807
nano SRR36760520 239711
unset REFERENCES
bash $B/run-real-illumina.sh SRR34913296 \
  $(seq -f "PX%.0f.1" -s, 279895 279902) $P/SRR34913296 reads/SRR34913296 \
  > logs/public_SRR34913296.log 2>&1
