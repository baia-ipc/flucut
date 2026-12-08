#!/bin/bash
# Consensus changes by arm: which of the positions where flucut's default
# run changes the IRMA consensus are also changed when flucut does only
# one thing, removing the primers at the internal ends or cutting the
# deletion reads (see README.md). Nothing is trimmed, mapped or
# assembled: the evaluation reads the consensus tables of the three runs.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   attribute   results/attributed_changes.tsv, arm_only_changes.tsv
#   summary     results/attribution_by_kind.tsv, attribution_by_gene.tsv,
#               arm_only_by_kind.tsv
#
# The dataset gives, per sample: sample and consensus_dir (the tables of
# the default run, in a directory IRMA-flucut-default; those of the arms
# in the directories IRMA-flucut-<arm> beside it).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(attribute summary)

study_requirements() {
  dataset_require sample,consensus_dir
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_attribute() {
  scripts
  dataset_samples sample,consensus_dir > "$OUT/work/samples.tsv"
  "$PYTHON" attribute_changes.py --samples "$OUT/work/samples.tsv" \
    --pair "$(settings_get pair)" \
    --internal-priming "$(settings_get internal_priming_arm)" \
    --deletion-cutting "$(settings_get deletion_cutting_arm)" \
    --out "$OUT/results"
}

step_summary() {
  scripts
  "$PYTHON" summarize_attribution.py "$OUT/results/attributed_changes.tsv" \
    "$OUT/results/arm_only_changes.tsv" "$OUT/results"
}

study_main "$@"
