#!/bin/bash
# Reference set performance: flucut run with its built-in reference set
# and with the IRMA seed panel, each scored against a truth: the origin of
# the read ends (the mapping check), the subtype and the chosen references,
# and the markers (see README.md).
#
# Usage: run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir>
#               [step ...]
#
#   run       flucut on every sample with each reference set of
#             settings.yaml (work/flucut/<set>/<sample>/); the trimmed
#             reads are kept for a dataset with mapping tables
#             (classifier_dir); a run that has finished is not repeated
#   truth     work/expected_markers.tsv and work/expected_subtype.tsv: the
#             truth of each sample (the genome, or the tools' readings of
#             the IRMA consensus)
#   subtype   results/subtype_calls.tsv, results/reference_calls.tsv and
#             the counts by set (results/subtype_summary.tsv)
#   markers   results/marker_calls.tsv, the counts by set and marker
#             (results/marker_summary.tsv) and the markers the sets report
#             differently (results/marker_differences.tsv)
#   ends      only for a dataset with mapping tables: the origin of each
#             read end by set against the mapping (results/ends/)
#
# The dataset gives sample and reads_1, and optionally reads_2, platform
# and flucut_options. For the truth it gives genome_path and
# expected_subtype_ha, expected_subtype_na (a genome), or truth (the
# directory of a simulated genome), or, for the IRMA readings,
# the table named in settings.yaml (marker_truth_tables) and a subtype
# column. For ends: classifier_dir (the mapping tables).
# FLUCUT is the flucut program; THREADS (per run) and JOBS (samples at
# once) set the parallelism.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(run truth subtype markers ends)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

study_setup() {
  DATA_ROOT=${FLUCUT_DATA:-$(dirname "$REPO")}
  export DATA_ROOT
  settings_list reference_sets name,option |
    awk -F'\t' -v OFS='\t' '{ for (i = 1; i <= 2; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/sets.tsv"
  if "$PYTHON" -m studylib.dataset check "$DATASET" \
       --columns classifier_dir > /dev/null 2>&1; then
    HAS_MAPPING=1
  else
    HAS_MAPPING=0
  fi
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options,platform |
    "$PYTHON" "$STUDIES/reference_set_comparison/scripts/run_list.py" \
    "$SETTINGS" > "$OUT/work/runs.tsv"
  export KEEP_READS=$HAS_MAPPING
  # REVERSE=1: the samples in reverse order, for a second run.sh on
  # another machine working on the same output
  cut -f1 "$OUT/work/runs.tsv" | { if [ "${REVERSE:-0}" = 1 ]; then tac; \
                                   else cat; fi; } |
    xargs -d '\n' -P "$JOBS" -n 1 "$STUDY_DIR/scripts/run_sample.sh"
  {
    echo -e "item\tvalue"
    echo -e "program\t$FLUCUT"
    echo -e "version\t$("$FLUCUT" -V 2>&1 | head -n 1)"
    echo -e "sha256\t$(sha256sum < "$FLUCUT" | cut -d' ' -f1)"
  } > "$OUT/results/flucut_build.tsv"
}

step_truth() {
  scripts
  "$PYTHON" make_truth.py "$DATASET" "$SETTINGS" "$REPO" "$OUT/work"
}

step_subtype() {
  scripts
  "$PYTHON" subtype_tables.py "$SETTINGS" "$OUT/work" "$OUT/results"
}

step_markers() {
  scripts
  "$PYTHON" marker_tables.py "$SETTINGS" "$OUT/work" "$OUT/results"
  "$PYTHON" set_differences.py "$OUT/results"
}

step_ends() {
  scripts
  [ "$HAS_MAPPING" = 1 ] || { echo "no mapping tables: no ends" >&2; return; }
  "$PYTHON" end_tables.py "$DATASET" "$OUT/work" "$OUT/results/ends" \
    "$STUDIES/read_classification_vs_mapping/scripts" "$THREADS"
}

study_main "$@"
