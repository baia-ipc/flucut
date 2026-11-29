#!/bin/bash
# The cost of compressing the output of flucut (run.sh compression; the
# variables of run.sh are in the environment): flucut with its defaults
# and --compress-level 1, 4, 6 (the default) and 9, on 1 and on
# TIMING_THREADS threads, on the reads of seed 1 of COMPRESSION_SET repeated
# TIMING_COPIES times, confined to the quietest processors as in
# timings.sh, COMPRESSION_REPS rounds. Output:
# results/compression.tsv (round, level, threads, wall s, CPU s, peak
# MB, load, CPU s of other programs, output MB).

set -euo pipefail
reps=${COMPRESSION_REPS:-3}
dir=$TIMING_DIR/compression
rm -rf "$dir"
mkdir -p "$dir"
for (( i = 0; i < TIMING_COPIES; i++ )); do
  gzip -dc "$W/sim/$COMPRESSION_SET/seed1/reads.fastq.gz" |
    awk -v c=$i 'NR % 4 == 1 { sub(/^@/, "@c" c "_") } 1'
done | gzip > "$dir/reads.fastq.gz"
cpus=$("$PYTHON" -I "$SCRIPTS/quiet_cpus.py" choose "$TIMING_THREADS" 30)
export MEASURE_CPUS=${cpus%%$'\t'*}
out=$OUT/results/compression.tsv
printf '%s\t' round level threads wall_s cpu_s peak_mb load1 other_cpu_s |
  sed 's/$/output_mb\n/' > "$out"
for (( round = 0; round <= reps; round++ )); do
  "$PYTHON" -I "$SCRIPTS/quiet_cpus.py" wait "$MEASURE_CPUS" 0.05 600 \
    > /dev/null ||
    true
  for level in 1 4 6 9; do
    for threads in 1 "$TIMING_THREADS"; do
      rm -rf "$dir/out"
      line=$("$PYTHON" -I "$BENCH/scoring/measure.py" \
        "$round"$'\t'"$level"$'\t'"$threads" \
        "flucut -q -j $threads --compress-level $level -o $dir/out \
         $dir/reads.fastq.gz" < /dev/null)
      size=$(du -m --apparent-size "$dir/out/reads.fastq.gz" | cut -f1)
      # (round 0 is not recorded: the first run of each)
      [ "$round" -gt 0 ] && printf '%s\t%s\n' "$line" "$size" >> "$out"
    done
  done
done
rm -rf "$dir"
rmdir "$TIMING_DIR" 2> /dev/null || true
