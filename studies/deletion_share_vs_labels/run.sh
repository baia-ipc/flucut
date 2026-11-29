#!/bin/bash
# Deletion share against labels: the share of the reads flucut puts in
# its class deletion, per sample and segment, beside labels of the same
# segments made without flucut (curators' flags, a deletion caller's
# breakpoints and genome shares); see README.md.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   trim     flucut on each sample (work/trim/<sample>/); what it reports
#            per read file and segment (results/flucut_*.tsv)
#   compare  flucut's deletion share per segment beside the labels
#            (results/deletion_reads.tsv)
#
# The dataset gives, per sample: sample, label (its name in the labels),
# reads_1 and optionally reads_2 and flucut_options; and the resource
# labels.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim compare)

study_requirements() {
  require_flucut
  dataset_require sample,label,reads_1 labels
}

trim_one() {  # <sample> <options> <reads>...
  local sample=$1 options=$2 out=$OUT/work/trim/$1
  shift 2
  rm -rf "$out"
  mkdir -p "$out" "$OUT/logs/flucut"
  # shellcheck disable=SC2086
  "$FLUCUT" $options -j "$THREADS" -v -L "$out/flucut.log" -o "$out" \
    "$@" > "$OUT/logs/flucut/$sample.log" 2>&1
}
export -f trim_one

step_trim() {
  dataset_samples sample,reads_1 flucut_options,reads_2 |
    awk -F'\t' '{ print $1, "\"" $3 "\"", $2, $4 }' |
    xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _ ||
    die "flucut failed on a sample: see $OUT/logs/flucut/"
  local args=() sample
  for sample in $(dataset_samples sample); do
    args+=("$sample=$OUT/work/trim/$sample/flucut_summary.json")
  done
  "$PYTHON" -m studylib.flucut_tables "$OUT/results" "${args[@]}"
}

step_compare() {
  { echo -e "sample\tlabel"; dataset_samples sample,label; } \
    > "$OUT/work/labels.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/share_against_labels.py" \
    "$OUT/work/labels.tsv" \
    "$(dataset_get resources.labels)" "$OUT/results"
}

study_main "$@"
