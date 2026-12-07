#!/bin/bash
# Reference set comparison: flucut on every sample with different
# reference sets, and what differs between them (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   run       flucut on every sample with each reference set of
#             settings.yaml (work/flucut/<set>/<sample>/); a run that
#             has finished is not repeated
#   collect   results/per_sample.tsv: what flucut reported, by sample and
#             set; results/differences.tsv: what differs from the first
#             set, by sample; results/summary_by_dataset.tsv: the samples
#             with each kind of difference
#
# The dataset gives sample and reads_1, and optionally reads_2, platform
# and flucut_options (see settings.yaml for a sheet without options).
# FLUCUT is the flucut program; THREADS (per run) and JOBS (samples at
# once) set the parallelism.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(run collect)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

study_setup() {
  DATA_ROOT=${FLUCUT_DATA:-$(dirname "$REPO")}
  export DATA_ROOT
  # settings: name, option, viruses ("-" where empty)
  settings_list reference_sets name,option,viruses |
    awk -F'\t' -v OFS='\t' '{ for (i = 1; i <= 3; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/sets.tsv"
}

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options,platform |
    "$PYTHON" "$STUDY_DIR/scripts/run_list.py" "$SETTINGS" \
    > "$OUT/work/runs.tsv"
  cut -f1 "$OUT/work/runs.tsv" |
    xargs -d '\n' -P "$JOBS" -n 1 "$STUDY_DIR/scripts/run_sample.sh"
}

step_collect() {
  local scripts=$STUDY_DIR/scripts r=$OUT/results
  "$PYTHON" "$scripts/per_sample_table.py" "$(dataset_get name)" \
    "$OUT/work/sets.tsv" "$OUT/work/runs.tsv" "$OUT/work/flucut" \
    > "$r/per_sample.tsv"
  "$PYTHON" "$scripts/differences_table.py" "$r/per_sample.tsv" \
    > "$r/differences.tsv"
  "$PYTHON" "$scripts/dataset_summary.py" "$r/differences.tsv" \
    > "$r/summary_by_dataset.tsv"
}

study_main "$@"
