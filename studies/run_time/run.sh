#!/bin/bash
# Run time: the wall-clock time and peak memory of each step of the
# processing of a dataset (flucut, the mapping-based check, IRMA), from
# the logs the processing wrote with GNU time (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   logs   results/run_times.tsv (per sample and step) and
#          results/run_times_summary.tsv (per step: samples, total
#          hours, median, shortest and longest, highest peak memory)
#
# The dataset gives sample and log_dir.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(logs)

study_requirements() {
  dataset_require sample,log_dir
}

step_logs() {
  dataset_samples sample,log_dir > "$OUT/work/logs.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/run_times.py" "$OUT/work/logs.tsv" \
    "$OUT/results/run_times.tsv" "$OUT/results/run_times_summary.tsv"
}

study_main "$@"
