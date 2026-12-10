#!/bin/bash
# Marker calls against the genome: flucut on each simulated sample, its
# subtype and its markers against what the genome says (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   truth    work/expected.tsv: the expected value of each marker and of
#            the cleavage site of each genome (scripts/genome_truth.py,
#            which reads the genome alone; of a mixture also its minor
#            genome, as <sample>@minor)
#   positions results/marker_positions.tsv: where each marker lies on its
#            segment in each genome, and results/segment_lengths.tsv: the
#            length of each segment (scripts/marker_positions.py)
#   run      flucut on every sample; only its summary and log are kept
#            (work/flucut/<sample>/); results/flucut_build.tsv: its
#            version and checksum
#   compare  results/marker_calls.tsv (per sample and marker) and
#            results/subtype_calls.tsv (per sample)
#   summary  the tables by depth, read length and factor, the mixtures and
#            the smallest depth and read length which are correct
#
# The dataset gives sample, genome, genome_path, factor, series, pairs,
# read_length, reads_1, expected_subtype_ha and expected_subtype_na, and
# optionally reads_2, flucut_options, minor_genome, minor_genome_path,
# minor_subtype and minor_fraction.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(truth positions run compare summary)

study_requirements() {
  require_flucut
  dataset_require sample,genome,genome_path,factor,series,pairs,read_length,\
reads_1,expected_subtype_ha,expected_subtype_na
}

genome_arguments() {
  local sample path minor
  while IFS=$'\t' read -r sample path minor; do
    echo "$sample=$path"
    [ -z "$minor" ] || echo "$sample@minor=$minor"
  done < <(dataset_samples sample,genome_path minor_genome_path)
}

step_truth() {
  local args
  mapfile -t args < <(genome_arguments)
  "$PYTHON" "$STUDY_DIR/scripts/genome_truth.py" \
    "$REPO/metadata/markers.yaml" "$OUT/work/expected.tsv" \
    "$(dataset_get virus)" "${args[@]}"
}

step_positions() {
  local args
  mapfile -t args < <(genome_arguments)
  "$PYTHON" "$STUDY_DIR/scripts/marker_positions.py" \
    "$REPO/metadata/markers.yaml" "$OUT/results/marker_positions.tsv" \
    "$OUT/results/segment_lengths.tsv" \
    "$(dataset_get virus)" "${args[@]}"
}

run_one() {
  local sample=$1 reads_1 reads_2 extra
  IFS=$'\t' read -r _ reads_1 reads_2 extra < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  [ "$reads_2" != - ] || reads_2=
  [ "$extra" != - ] || extra=
  local out=$OUT/work/flucut/$sample
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out" -L "$out.log" $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  # the calls are in the summary: the trimmed reads are not needed
  find "$out" -name '*.fastq.gz' -delete
}
export -f run_one

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options |
    awk -F'\t' -v OFS='\t' '{ NF = 4; for (i = 1; i <= 4; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
  {
    echo -e "item\tvalue"
    echo -e "program\t$FLUCUT"
    echo -e "version\t$("$FLUCUT" -V 2>&1 | head -n 1)"
    echo -e "sha256\t$(sha256sum < "$FLUCUT" | cut -d' ' -f1)"
  } > "$OUT/results/flucut_build.tsv"
}

step_compare() {
  # the samples table of the dataset, as the comparison reads it
  cp "$(dataset_get samples)" "$OUT/work/dataset_samples.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/compare.py" "$OUT/work/dataset_samples.tsv" \
    "$OUT/work/expected.tsv" "$OUT/work/flucut" "$OUT/results"
}

step_summary() {
  "$PYTHON" "$STUDY_DIR/scripts/summaries.py" "$OUT/results" \
    "$(settings_get base_pairs)" "$(settings_get full_read_length)"
}

study_main "$@"
