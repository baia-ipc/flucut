#!/bin/bash
# Primer error allowance: flucut run with each of several error rates
# allowed in a primer (-e) on the first reads of each sample; what it
# finds with each, and how many of the reads that begin with a conserved
# terminus keep their primer found (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   sweep   the first reads of each sample (work/sweep/<sample>/), and
#           flucut on them with each value (work/sweep/<sample>/e<value>/)
#   table   results/error_sweep.tsv: one row per sample and value
#
# The settings give the values (errors) and the number of reads (reads).
# The dataset gives, per sample: sample, reads_1 and, optionally,
# flucut_options (e.g. -p illumina).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(sweep table)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

sweep_one() {  # <sample> <reads_1> [<options>]
  local sample=$1 r1=$2 options=${3:-} dir=$OUT/work/sweep/$1 e
  mkdir -p "$dir" "$OUT/logs/flucut"
  { zcat -f "$r1" || true; } | head -n $((4 * READS)) | gzip -1 \
    > "$dir/reads.fastq.gz"
  for e in $ERRORS; do
    rm -rf "$dir/e$e"
    # shellcheck disable=SC2086
    "$FLUCUT" $options -e "$e" -j "$THREADS" -o "$dir/e$e" \
      "$dir/reads.fastq.gz" > "$OUT/logs/flucut/${sample}_e$e.log" 2>&1
  done
}
export -f sweep_one

step_sweep() {
  export ERRORS READS
  ERRORS=$(settings_get errors)
  READS=$(settings_get reads)
  dataset_samples sample,reads_1 flucut_options |
    awk -F'\t' '{ print $1, $2, "\"" $3 "\"" }' |
    xargs -P "$JOBS" -L 1 bash -c 'sweep_one "$@"' _ ||
    die "flucut failed on a sample: see $OUT/logs/flucut/"
}

step_table() {
  # shellcheck disable=SC2046
  "$PYTHON" "$STUDY_DIR/scripts/sweep_table.py" "$OUT/work/sweep" \
    $(settings_get errors) > "$OUT/results/error_sweep.tsv"
}

study_main "$@"
