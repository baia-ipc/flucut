#!/bin/bash
# Cleavage-site verdicts: what flucut reads at the haemagglutinin
# cleavage site of each sample, and how far its verdict rule holds up.
# Where the dataset gives a consensus reading of each sample, the three
# thresholds of the rule are refitted on part of the samples and applied
# to the rest; where it gives a deposited haemagglutinin, the residues
# read from the reads are put beside the deposited ones (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   flucut     flucut on the reads of every sample; the cleavage-site
#              part of its summary is kept in results/sites/<sample>/
#   sites      results/sites.tsv (one row per sample), site_readings.tsv
#              (the readings of each sample) and verdict_rates.tsv
#   rule       the thresholds refitted and evaluated apart from the fit;
#              runs where the dataset gives the resource
#              consensus_readings
#   deposited  the residues read against the deposited haemagglutinin;
#              runs where the dataset gives the column deposited_ha_path
#
# The dataset gives sample and reads_1, and optionally reads_2,
# flucut_options, deposited_ha_path, and the resource
# consensus_readings.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(flucut sites rule deposited)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

has_column() {
  "$PYTHON" -m studylib.dataset check "$DATASET" --columns "$1" \
    > /dev/null 2>&1
}

has_resource() {
  "$PYTHON" -m studylib.dataset get "$DATASET" "resources.$1" \
    > /dev/null 2>&1
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

# flucut on one sample, as a laboratory would run it: its own choice of
# reference and its own classification of the reads. Only the
# cleavage-site part of the summary is kept; the trimmed reads are not.
run_one() {
  local sample=$1 reads_1 reads_2 extra site
  site=$OUT/results/sites/$sample/cleavage_site.json
  [ -s "$site" ] && { echo "$sample: read already"; return 0; }
  IFS=$'\t' read -r _ reads_1 reads_2 extra < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  reads_2=$(nodash "$reads_2")
  extra=$(nodash "$extra")
  local work=$OUT/work/flucut/$sample
  rm -rf "$work"
  mkdir -p "$work" "$(dirname "$site")"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$work" -L "$work.log" $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  find "$work" -name '*.fastq.gz' -delete
  "$PYTHON" "$STUDY_DIR/scripts/site_json.py" \
    "$work/flucut_summary.json" "$site"
  echo "$sample: read"
}
export -f run_one nodash

step_flucut() {
  dataset_samples sample,reads_1 reads_2,flucut_options |
    awk -F'\t' -v OFS='\t' '{ NF = 4; for (i = 1; i <= 4; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
}

step_sites() {
  "$PYTHON" "$STUDY_DIR/scripts/site_table.py" "$OUT/results"
  "$PYTHON" "$STUDY_DIR/scripts/verdict_rates.py" "$OUT/results"
}

step_rule() {
  if ! has_resource consensus_readings; then
    echo "the dataset gives no consensus readings: nothing to fit against"
    return 0
  fi
  "$PYTHON" "$STUDY_DIR/scripts/fit_thresholds.py" "$OUT/results"
  "$PYTHON" "$STUDY_DIR/scripts/threshold_roles.py" "$OUT/results"
}

step_deposited() {
  if ! has_column deposited_ha_path; then
    echo "the dataset names no deposited haemagglutinin: nothing to"\
         "compare with"
    return 0
  fi
  "$PYTHON" "$STUDY_DIR/scripts/deposited_sites.py" "$OUT/results"
}

study_main "$@"
