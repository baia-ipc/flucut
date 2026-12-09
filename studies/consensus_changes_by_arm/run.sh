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
#   support     results/support_changes.tsv: the positions that become N,
#               which the tables of changes do not list
#   attribute   results/attributed_changes.tsv, arm_only_changes.tsv
#   summary     results/attribution_by_kind.tsv, attribution_by_gene.tsv,
#               arm_only_by_kind.tsv
#   table       results/table_by_site.tsv, table_by_site.md,
#               attribution_by_group.tsv: the changes the arm removing
#               the internal primers also makes, by site and kind
#   site        results/site_outcomes.tsv: the residue of the sites of the
#               settings (sites) before and after the default run, for each
#               sample, and whether the fixing of internal priming makes the
#               change (run apart, on the datasets of influenza A)
#   check       (run apart, on the samples that have the control arm)
#               results/check_by_change.tsv, check_by_sample.tsv: which
#               other changes of flucut reproduce each change of the
#               default run, and what IRMA changes on the same reads
#
# The dataset gives, per sample: sample and consensus_dir (the tables of
# the default run, in a directory IRMA-flucut-default; those of the arms
# in the directories IRMA-flucut-<arm> beside it) and, optionally, group.
# The settings give the groups of the table of each dataset.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(support attribute summary table site check)
DEFAULT_STEPS=(support attribute summary table)

study_requirements() {
  dataset_require sample,consensus_dir,irma_untrimmed_dir,irma_dir \
    classifier_reference_panel
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_support() {
  scripts
  dataset_samples sample,irma_untrimmed_dir,irma_dir \
    classifier_dir,references_path > "$OUT/work/irma_runs.tsv"
  mkdir -p "$OUT/results"
  "$PYTHON" support_changes.py --samples "$OUT/work/irma_runs.tsv" \
    --pairs "$(settings_get pair)" "$(settings_get internal_priming_arm)" \
    "$(settings_get deletion_cutting_arm)" \
    --numbering "$(dataset_get resources.classifier_reference_panel)" \
    --out "$OUT/results/support_changes.tsv"
}

step_attribute() {
  scripts
  dataset_samples sample,consensus_dir > "$OUT/work/samples.tsv"
  "$PYTHON" attribute_changes.py --samples "$OUT/work/samples.tsv" \
    --pair "$(settings_get pair)" \
    --internal-priming "$(settings_get internal_priming_arm)" \
    --deletion-cutting "$(settings_get deletion_cutting_arm)" \
    --support "$OUT/results/support_changes.tsv" \
    --out "$OUT/results"
}

step_summary() {
  scripts
  "$PYTHON" summarize_attribution.py "$OUT/results/attributed_changes.tsv" \
    "$OUT/results/arm_only_changes.tsv" "$OUT/results"
}

step_table() {
  scripts
  local name groups=() label prefix
  name=$(dataset_get name)
  dataset_samples sample group > "$OUT/work/groups.tsv"
  while IFS=$'\t' read -r label prefix; do
    groups+=("$label=$prefix")
  done < <(settings_list "groups.$name" label,group)
  "$PYTHON" table_by_site.py \
    --attributed "$OUT/results/attributed_changes.tsv" \
    --samples "$OUT/work/groups.tsv" --groups "${groups[@]}" \
    --out "$OUT/results"
  "$PYTHON" format_table.py "$OUT/results/table_by_site.md" \
    "$OUT/results/table_by_site.tsv"
}

step_site() {
  scripts
  local sites=() gene residue
  dataset_samples sample group > "$OUT/work/groups.tsv"
  while IFS=$'\t' read -r gene residue; do
    sites+=("$gene:$residue")
  done < <(settings_list sites gene,residue)
  "$PYTHON" site_outcomes.py --attributed "$OUT/results/attributed_changes.tsv" \
    --samples "$OUT/work/groups.tsv" --sites "${sites[@]}" \
    --out "$OUT/results/site_outcomes.tsv"
}

step_check() {
  scripts
  dataset_samples sample,consensus_dir > "$OUT/work/samples.tsv"
  "$PYTHON" check_arms.py --samples "$OUT/work/samples.tsv" \
    --pair "$(settings_get pair)" --control "$(settings_get control_arm)" \
    --rerun "$(settings_get rerun)" \
    --arms $(settings_get internal_priming_arm) \
    $(settings_get deletion_cutting_arm) $(settings_get check_arms) \
    --out "$OUT/results"
}

study_main "$@"
