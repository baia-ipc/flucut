#!/bin/bash
# Scheme detection: the primer scheme flucut chooses from the reads
# (-s auto) in each sample, against the scheme of the sample's protocol
# (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   run      flucut -s auto on every sample; only its summary and log
#            are kept (work/flucut/<sample>/)
#   choice   results/choice.tsv: the scheme chosen in each sample, the
#            counts it was chosen on, and whether it is the one expected;
#            results/choice_by_protocol.tsv: the same summed by protocol
#
# The dataset gives sample, reads_1, primer_scheme (the scheme expected,
# "untailed", "none" or "-") and optionally reads_2, platform, protocol and
# flucut_options (added to -s auto for that sample).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(run choice)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1,primer_scheme
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

run_one() {
  local sample=$1 reads_1 reads_2 extra
  IFS=$'\t' read -r _ reads_1 reads_2 extra < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  reads_2=$(nodash "$reads_2")
  extra=$(nodash "$extra")
  local out=$OUT/work/flucut/$sample
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out" -L "$out.log" -s auto $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  # the choice is in the summary: the trimmed reads are not needed
  find "$out" -name '*.fastq.gz' -delete
}
export -f run_one nodash

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options |
    awk -F'\t' -v OFS='\t' '{ NF = 4; for (i = 1; i <= 4; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
}

step_choice() {
  dataset_samples sample,primer_scheme platform,protocol |
    awk -F'\t' -v OFS='\t' '{ print $1, ($3 == "" ? "-" : $3),
                              ($4 == "" ? "-" : $4), $2 }' \
    > "$OUT/work/expected.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/choice_table.py" "$OUT/work/expected.tsv" \
    "$OUT/work/flucut" > "$OUT/results/choice.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/choice_summary.py" \
    "$OUT/results/choice.tsv" > "$OUT/results/choice_by_protocol.tsv"
}

study_main "$@"
