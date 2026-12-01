#!/bin/bash
# The benchmark on simulated reads: every command that was run.
# Four series at a time, each with IRMA on 4 cores (16 threads in all).
set -euo pipefail
cd "$(dirname "$0")"
. ./env.sh
B=/home/baia/prj/flucut/code/benchmark
S=simulated
export NSLOTS=4
[ -s $S/genome/genome.fasta ] || bash $B/make-genome.sh $S/genome
G=$S/genome/genome.fasta
mkdir -p logs
# the simulated reads
[ -d $S/sim ] || python3 -I $B/simulate.py $G $S/sim > logs/simulate_sim.log
[ -d $S/sim_barcoded ] || python3 -I $B/simulate.py $G $S/sim_barcoded \
  --barcodes 4 > logs/simulate_sim_barcoded.log
for e in 0.01 0.02 0.08 0.12; do
  [ -d $S/sim_error_$e ] || python3 -I $B/simulate.py $G $S/sim_error_$e \
    --error-rate $e > logs/simulate_sim_error_$e.log
done
[ -d $S/sim_joined ] || python3 -I $B/simulate.py $G $S/sim_joined \
  --joined-share 0.05 > logs/simulate_sim_joined.log
# flucut alone, by its options (no IRMA)
bash $B/run-flucut-options.sh $S/sim $S/flucut_options/error_0.04 \
  > logs/flucut_options_error_0.04.log 2>&1
bash $B/run-flucut-options.sh $S/sim_barcoded $S/flucut_options/barcoded \
  > logs/flucut_options_barcoded.log 2>&1
bash $B/run-flucut-options.sh $S/sim_joined $S/flucut_options/joined \
  > logs/flucut_options_joined.log 2>&1
for e in 0.01 0.02 0.08 0.12; do
  bash $B/run-flucut-options.sh $S/sim_error_$e \
    $S/flucut_options/error_$e > logs/flucut_options_error_$e.log 2>&1
done
# the tools and the IRMA consensus
bash $B/run-irma-checks.sh $G $S/irma_checks $FLUCUT $IRMA \
  > logs/irma_checks.log 2>&1 &
bash $B/run-tools.sh $S/sim $S/tools > logs/tools.log 2>&1 &
bash $B/run-tools.sh $S/sim_barcoded $S/tools_barcoded \
  > logs/tools_barcoded.log 2>&1 &
bash $B/run-coverage.sh $G $S/low_coverage $FLUCUT $IRMA $IRMA_CORE \
  > logs/low_coverage.log 2>&1 &
wait
