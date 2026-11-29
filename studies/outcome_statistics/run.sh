#!/bin/bash
# Outcome statistics: statistics of per-sample outcomes measured by other
# evaluations, whose samples cluster by sequencing run (see README.md):
# exact and run-resampled intervals of proportions, an outcome against a
# property of the sample with depth and run effects, and the
# Benjamini-Hochberg correction of per-position tests. Nothing is
# measured again: the tables come from the dataset.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   intervals  results/proportion_intervals.tsv
#   model      results/chemistry_model.tsv, chemistry_groups.tsv,
#              chemistry_model.txt
#   tests      results/fisher_fdr_positions.tsv, fisher_fdr_summary.tsv
#              (about two minutes for 200,000 tests)
#
# The dataset gives, per sample: sample and run; and the resource
# reported_statistics (the definitions of the statistics), with the
# resources it names.
#
# R is that of envs/outcome_statistics.yml, at .conda/outcome_statistics
# beside the repository, unless STATISTICS_R names another Rscript.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(intervals model tests)

study_requirements() {
  dataset_require sample,run reported_statistics
}

study_setup() {
  local env=$(dirname "$REPO")/.conda/outcome_statistics
  RSCRIPT=${STATISTICS_R:-$env/bin/Rscript}
  [ -x "$RSCRIPT" ] ||
    die "no Rscript $RSCRIPT: create the environment of envs/" \
        "outcome_statistics.yml (see README.md) or set STATISTICS_R"
  # the environment's own packages only, not a personal R library
  rscript() { R_LIBS_USER=/nonexistent R_LIBS= "$RSCRIPT" --vanilla "$@"; }
  local prefix
  prefix=$(dirname "$(dirname "$RSCRIPT")")
  if [ ! -f "$OUT/run_info/r_environment.txt" ]; then
    { conda list -p "$prefix" --export 2> /dev/null ||
        rscript -e 'print(sessionInfo())'; } > "$OUT/run_info/r_environment.txt"
  fi
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_intervals() {
  scripts
  "$PYTHON" prepare.py proportions "$OUT/work/proportions.tsv"
  rscript proportion_intervals.R --samples "$OUT/work/proportions.tsv" \
    --out "$OUT/results/proportion_intervals.tsv" \
    --resamples "$(settings_get resamples)" --seed "$(settings_get seed)"
}

step_model() {
  scripts
  "$PYTHON" prepare.py model "$OUT/work/model.tsv" \
    "$OUT/work/model_labels.tsv"
  rscript chemistry_model.R --samples "$OUT/work/model.tsv" \
    --labels "$OUT/work/model_labels.tsv" --out "$OUT/results" \
    --quadrature "$(settings_get quadrature)"
}

step_tests() {
  scripts
  "$PYTHON" prepare.py tests "$OUT/work/test_groups.tsv" \
    "$OUT/work/tests.tsv"
  rscript fisher_fdr.R --groups "$OUT/work/test_groups.tsv" \
    --settings "$OUT/work/tests.tsv" --out "$OUT/results" \
    --alpha "$(settings_get alpha)" --wider "$(settings_get wider_q)"
}

study_main "$@"
