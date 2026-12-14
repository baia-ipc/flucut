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
# minor_subtype and minor_fraction, and flucut_dir: the output of an
# earlier flucut run of the sample (with its flucut_summary.json), which
# `run` links instead of running flucut again.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(truth positions run compare summary)

# whether some sample has no earlier flucut run, so that flucut must run
needs_flucut() {
  dataset_samples sample flucut_dir |
    awk -F'\t' '$2 == "" { found = 1 } END { exit !found }'
}

study_requirements() {
  ! needs_flucut || require_flucut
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
  local sample=$1 reads_1 reads_2 extra earlier
  IFS=$'\t' read -r _ reads_1 reads_2 extra earlier < <(
    awk -F'\t' -v s="$sample" '$1 == s' "$OUT/work/samples.tsv")
  [ "$reads_2" != - ] || reads_2=
  [ "$extra" != - ] || extra=
  local out=$OUT/work/flucut/$sample
  if [ -n "$earlier" ] && [ "$earlier" != - ]; then
    rm -rf "$out"
    mkdir -p "$(dirname "$out")"
    ln -s "$earlier" "$out"
    return
  fi
  # a sample already read is kept; one being read by another runner of
  # the same output directory (on another machine) is left to it
  [ -s "$out/flucut_summary.json" ] && return 0
  mkdir -p "$(dirname "$out")"
  mkdir "$out.lock" 2>/dev/null || return 0
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out" -L "$out.log" $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  # the calls are in the summary: the trimmed reads are not needed
  find "$out" -name '*.fastq.gz' -delete
  rmdir "$out.lock"
}
export -f run_one

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options,flucut_dir |
    awk -F'\t' -v OFS='\t' '{ NF = 5; for (i = 1; i <= 5; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
  {
    echo -e "item\tvalue"
    if needs_flucut; then
      echo -e "program\t$FLUCUT"
      echo -e "version\t$("$FLUCUT" -V 2>&1 | head -n 1)"
      echo -e "sha256\t$(sha256sum < "$FLUCUT" | cut -d' ' -f1)"
    fi
    earlier_runs_build
  } > "$OUT/results/flucut_build.tsv"
}

# the program and version the earlier runs (the linked ones) name in
# their summaries
earlier_runs_build() {
  "$PYTHON" - "$OUT/work/flucut" <<'PY'
import glob, json, os, sys
found = set()
for path in glob.glob(sys.argv[1] + "/**/flucut_summary.json",
                      recursive=True):
  if not os.path.islink(os.path.dirname(path)):
    continue
  d = json.load(open(path))
  found.add((d.get("command", "").split(" ")[0], d.get("version", "")))
for program, version in sorted(found):
  print("earlier_run_program\t" + program)
  print("earlier_run_version\tflucut " + version)
PY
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
