#!/bin/bash
# Time and memory: every command that was run. Nothing else of the
# benchmark runs at the same time; the tools are confined to 4
# processors (MEASURE_CPUS, default 28-31).
# Usage: ./run_timings.sh <scratch dir>   (for the pooled reads)
set -euo pipefail
scratch=$1
cd "$(dirname "$0")"
. ./env.sh
B=/home/baia/prj/flucut/code/benchmark
export MEASURE_CPUS=${MEASURE_CPUS:-28-31}
mkdir -p timings logs
{ date; uptime; lscpu | grep -E 'Model name|^CPU\(s\)';
  echo "MEASURE_CPUS=$MEASURE_CPUS"; } \
  > timings/machine.txt
# 32,000 simulated reads (the 3200 reads 10 times), three times each
for i in 1 2 3; do
  bash $B/run-speed.sh simulated/sim timings/reads_32000_run$i \
    > logs/speed_run$i.log 2>&1
  bash $B/run-speed.sh simulated/sim_barcoded \
    timings/reads_32000_barcoded_run$i > logs/speed_barcoded_run$i.log 2>&1
  rm -rf timings/reads_32000*_run$i/{flucut*,barbell,*.fastq*,*.bam*}
done
# the scale of a run: the three Nanopore runs, 6 times (1,129,506 reads)
pool=$scratch/pooled.fastq.gz
for c in 1 2 3 4 5 6; do
  for r in SRR36760543 SRR36760506 SRR36760520; do
    gzip -dc reads/$r/$r.fastq.gz |
      awk -v c=$c 'NR % 4 == 1 { sub(/^@/, "@c" c "_") } 1'
  done
done | gzip -1 > $pool
refs=reads/h5n1_complete_segments/QB222556-QB222563.fasta
table=timings/run_scale.tsv
printf 'run\tflucut\twall_s\tcpu_s\tpeak_mb\n' > $table
for i in 1 2 3; do
  for v in "default:" "r-off:-r off" "complete-segments:-r $refs"; do
    python3 -I $B/measure.py "$i"$'\t'"${v%%:*}" \
      "$FLUCUT -q -j 4 ${v#*:} -o $scratch/scale $pool" >> $table
    cp $scratch/scale/summary.tsv timings/run_scale_${v%%:*}_summary.tsv
    rm -rf $scratch/scale
  done
done
rm $pool
