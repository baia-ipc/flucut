#!/bin/bash
# Read order: does the choice of flucut change when the reads of a
# Nanopore run come in another order? flucut chooses the reference of
# each segment, the subtype and the primer scheme from the first reads of
# a file; here the reads of each sample are put in random orders and
# flucut is run on each (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   jobs      work/jobs.txt: the runs to make (a sample in an arm)
#   run       flucut on each job; HOSTS (machines of the shared disk,
#             default this one) share the jobs, JOBS runs at once on each
#   lengths   results/read_lengths.tsv: the read lengths of the first
#             reads and of all reads of each sample
#   compare   results/: what flucut chose, in the order of the file, in
#             each random order and from the first reads only
#
# The dataset gives sample and reads_1; samples of another platform than
# the one in the settings (column platform, if the dataset has it) are
# left out.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(jobs run lengths compare)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

samples_of_the_platform() {
  local platform
  platform=$(settings_get platform nanopore)
  dataset_samples sample,reads_1 platform |
    awk -F'\t' -v p="$platform" '$3 == "" || $3 == p { print $1 "\t" $2 }'
}

step_jobs() {
  local seeds
  seeds=$(settings_get seeds 10)
  samples_of_the_platform > "$OUT/work/samples.tsv"
  ! grep -q ' ' "$OUT/work/samples.tsv" || die "a name or path holds a space"
  awk -F'\t' -v n="$seeds" '{
    print $1, "order", $2
    print $1, "first", $2
    for (k = 1; k <= n; k++) print $1, "seed" k, $2 }' \
    "$OUT/work/samples.tsv" > "$OUT/work/jobs.txt"
  wc -l < "$OUT/work/jobs.txt" | sed 's/$/ runs to make/'
}

# the jobs of one machine: its lines of jobs.txt, JOBS at a time
run_on() {
  local host=$1 slice=$2
  local cmd=(env "OUT=$OUT" "FLUCUT=$FLUCUT" "PYTHON=$PYTHON"
             "PYTHONPATH=$PYTHONPATH" "THREADS=$THREADS"
             "FIRST_READS=$(settings_get first_reads 2000)"
             "OPTIONS=${OPTIONS:-}"
             xargs -P "$JOBS" -L 1 "$STUDY_DIR/scripts/one_run.sh")
  if [ "$host" = "$(hostname -s)" ] || [ "$host" = localhost ]; then
    "${cmd[@]}" < "$slice"
  else
    ssh -o BatchMode=yes "$host" "$(printf '%q ' "${cmd[@]}")" < "$slice"
  fi
}

step_run() {
  local hosts=(${HOSTS:-localhost}) i pids=() fail=0
  rm -rf "$OUT/work/slices"
  mkdir -p "$OUT/work/slices"
  awk -v n="${#hosts[@]}" -v d="$OUT/work/slices" \
    '{ print > (d "/" (NR % n)) }' "$OUT/work/jobs.txt"
  for i in "${!hosts[@]}"; do
    [ -f "$OUT/work/slices/$i" ] || continue
    run_on "${hosts[$i]}" "$OUT/work/slices/$i" &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p" || fail=1; done
  [ $fail -eq 0 ] || die "a machine failed: run the step again (finished runs are kept)"
}

step_lengths() {
  PYTHONPATH=$STUDY_DIR/scripts:$PYTHONPATH "$PYTHON" \
    "$STUDY_DIR/scripts/read_lengths.py" "$OUT/work/samples.tsv" \
    "$(settings_get first_reads 2000)" "$JOBS" \
    > "$OUT/results/read_lengths.tsv"
}

step_compare() {
  "$PYTHON" "$STUDY_DIR/scripts/compare_orders.py" "$OUT/work/samples.tsv" \
    "$OUT/work/flucut" "$(settings_get seeds 10)" "$OUT/results"
}

study_main "$@"
