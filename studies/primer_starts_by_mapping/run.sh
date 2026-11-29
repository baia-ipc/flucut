#!/bin/bash
# Primer starts by mapping: where the reads that begin with a primer were
# primed, found by mapping the raw reads, independently of flucut's own
# primer search; the internal sites where the primer wrote its bases into
# the reads, the segment ends primed by the primer of another segment,
# and the sites flucut reports beside them (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   trim    flucut on each sample (work/trim/<sample>/): the references it
#           chooses and the internal priming sites it reports
#           (results/flucut_*.tsv)
#   map     the raw reads, each on its own, mapped with minimap2 -ax sr to
#           the references flucut chose (work/mapped/<sample>.bam)
#   starts  the reads that start with a primer of the dataset's type, by
#           segment, end and site (results/primer_*.tsv), and the share
#           of another pair's primer at each segment end
#           (results/terminal_pairs.tsv)
#   sites   the internal sites beside flucut's (results/internal_sites.tsv)
#
# The dataset gives, per sample: sample, reads_1, reads_2 and, optionally,
# flucut_options; its virus names the primers searched (the scheme of
# metadata/primers.yaml of this repository).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim map starts sites)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1,reads_2
}

samples() { dataset_samples sample; }

trim_one() {  # <sample> <reads_1> <reads_2> [<options>]
  local sample=$1 r1=$2 r2=$3 options=${4:-} out=$OUT/work/trim/$1
  rm -rf "$out"
  mkdir -p "$out" "$OUT/logs/flucut"
  # shellcheck disable=SC2086
  "$FLUCUT" $options -j "$THREADS" -v -L "$out/flucut.log" -o "$out" \
    "$r1" "$r2" > "$OUT/logs/flucut/$sample.log" 2>&1
}
export -f trim_one

step_trim() {
  dataset_samples sample,reads_1,reads_2 flucut_options |
    awk -F'\t' '{ print $1, $2, $3, "\"" $4 "\"" }' |
    xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _ ||
    die "flucut failed on a sample: see $OUT/logs/flucut/"
  local args=() sample
  for sample in $(samples); do
    args+=("$sample=$OUT/work/trim/$sample/flucut_summary.json")
  done
  "$PYTHON" -m studylib.flucut_tables "$OUT/results" "${args[@]}"
}

step_map() {
  local sample r1 r2 out=$OUT/work/mapped bin
  bin=$(dirname "$PYTHON")
  mkdir -p "$out" "$OUT/logs/minimap2"
  dataset_samples sample,reads_1,reads_2 |
    while IFS=$'\t' read -r sample r1 r2; do
      echo "minimap2: $sample"
      "$PYTHON" "$STUDY_DIR/scripts/chosen_references.py" \
        "$OUT/work/trim/$sample/flucut_summary.json" \
        > "$out/$sample.refs.fasta"
      "$bin/minimap2" -ax sr -t "$THREADS" "$out/$sample.refs.fasta" \
        <(zcat "$r1" "$r2") 2> "$OUT/logs/minimap2/$sample.log" |
        "$bin/samtools" sort -@ 2 -o "$out/$sample.bam" - \
        2>> "$OUT/logs/minimap2/$sample.log"
      "$bin/samtools" index "$out/$sample.bam"
    done
}

# the primers of the scheme of the dataset's type
primers() { echo "$REPO/metadata/primers.yaml"; }

step_starts() {
  [ "$(dataset_get virus)" = B ] ||
    die "the primer test knows the primers of influenza B only"
  # shellcheck disable=SC2046
  SAMTOOLS=$(dirname "$PYTHON")/samtools \
    "$PYTHON" "$STUDY_DIR/scripts/primer_starts.py" "$(primers)" \
    "$OUT/work/mapped" "$OUT/results" $(samples)
  "$PYTHON" "$STUDY_DIR/scripts/terminal_pairs.py" "$OUT/results"
}

step_sites() {
  "$PYTHON" "$STUDY_DIR/scripts/compare_sites.py" "$OUT/results" \
    "$(primers)" "$OUT/work/mapped"
}

study_main "$@"
