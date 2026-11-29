#!/bin/bash
# Chosen reference identity: how close the reference flucut chooses for
# each segment is to the genome the reads come from, against the closest
# reference of the same set (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   choose    flucut on the reads of every sample (--virus of the dataset,
#             and the options of the settings), its summary kept in
#             work/flucut/<sample>/
#   identity  results/identity.tsv: for each sample and segment, the
#             closest reference of the set and the one flucut chose,
#             with their identity to the segment of the genome
#
# The dataset gives sample, reads_1 (reads_2 optional) and truth (the
# directory of benchmark/simulation/simulate.py, whose genome.fasta is
# the genome the reads were simulated from).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(choose identity)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1,truth
}

choose_one() {
  local sample=$1 reads_1=$2 reads_2=$3 out=$OUT/work/flucut/$1
  [ "$reads_2" != - ] || reads_2=
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out" -L "$out.log" --virus "$VIRUS" \
    $OPTIONS "$reads_1" ${reads_2:+"$reads_2"}
  # only the summary is read: the trimmed reads are not kept
  find "$out" -name '*.fastq.gz' -delete
}
export -f choose_one

step_choose() {
  export VIRUS OPTIONS
  VIRUS=$(dataset_get virus | tr 'AB' 'ab')
  OPTIONS=$(settings_get options "")
  dataset_samples sample,reads_1 reads_2 |
    awk -F'\t' -v OFS='\t' '{ if ($3 == "") $3 = "-"; print }' |
    tr '\t' ' ' | xargs -P "$JOBS" -L 1 bash -c 'choose_one "$@"' _
}

step_identity() {
  dataset_samples sample,truth > "$OUT/work/samples.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/identity.py" "$OUT/work/samples.tsv" \
    "$OUT/work/flucut" "$(dataset_get virus)" |
    sorted_table "$OUT/results/identity.tsv"
}

study_main "$@"
