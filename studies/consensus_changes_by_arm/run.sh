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
#   events      results/indel_events.tsv, polymerase_frames.tsv: the
#               insertions and deletions between the consensus of the raw
#               reads and that of the deletions-only arm, of every length,
#               and the reading frame of each polymerase segment in both
#   counts      results/deletions_*.tsv: what the deletions-only arm
#               changes, counted by group: positions by where they lie
#               relative to the deleted regions, by gene, the deleted
#               regions, the insertions and deletions, the reading frames,
#               the markers, the codons and the substituted bases, and the
#               positions themselves (deletions_positions.tsv)
#   errors      results/error_*.tsv, errors_by_*.tsv: the differences sorted
#               into the errors deletion reads cause in the consensus of the
#               raw reads (a lost region, bases from the flank of a read
#               aligned across a junction), and what the insertions and
#               deletions do to the protein
#   split_reads results/split_read_junctions.tsv: for a dataset without a
#               classifier folder (Illumina), the junctions at the changed
#               positions, from the reads that split there; run errors, then
#               split_reads, then errors again, which then uses them
#   allele_weight  results/allele_weight_positions.tsv,
#               allele_weight_summary.tsv:
#               at the changed positions and at control positions, the bases of
#               the deletion reads and of the other reads in the IRMA alignment
#               of the raw reads, and whether the other reads alone give the
#               call of the cut consensus (not run by default: it reads every
#               read table of the classifier; --jobs samples at a time;
#               allele_weight.py --shard i/n splits it over machines)
#   priming     results/priming_sites.tsv, priming_depth.tsv: the internal
#               priming sites and the depth by read origin that flucut
#               reports in the run that only removes the internal primers
#               (pool_priming.py puts several datasets together), and
#               results/deletion_depth.tsv: the depth by read origin in the
#               run that only cuts the deletion reads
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
STEPS=(support attribute summary table events counts errors split_reads
       part_depth allele_weight priming site check)
DEFAULT_STEPS=(support attribute summary table events counts errors priming)

study_requirements() {
  dataset_require sample,consensus_dir,flucut_dir,irma_untrimmed_dir,irma_dir \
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
    --dataset "$DATASET" --out "$OUT/results/support_changes.tsv"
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

step_events() {
  scripts
  dataset_samples sample,irma_untrimmed_dir,irma_dir \
    > "$OUT/work/irma_runs_events.tsv"
  "$PYTHON" deletion_events.py --samples "$OUT/work/irma_runs_events.tsv" \
    --arm "$(settings_get deletion_cutting_arm)" --dataset "$DATASET" \
    --events "$OUT/results/indel_events.tsv" \
    --frames "$OUT/results/polymerase_frames.tsv"
}

step_counts() {
  scripts
  local name groups=() label prefix arm
  name=$(dataset_get name)
  arm=$(settings_get deletion_cutting_arm)
  dataset_samples sample,consensus_dir group > "$OUT/work/samples_groups.tsv"
  while IFS=$'\t' read -r label prefix; do
    groups+=("$label=$prefix")
  done < <(settings_list "groups.$name" label,group)
  "$PYTHON" count_events.py --samples "$OUT/work/samples_groups.tsv" \
    --groups "${groups[@]}" --arm "$arm" \
    --support "$OUT/results/support_changes.tsv" \
    --events "$OUT/results/indel_events.tsv" \
    --frames "$OUT/results/polymerase_frames.tsv" --out "$OUT/results"
  "$PYTHON" count_residues.py --samples "$OUT/work/samples_groups.tsv" \
    --groups "${groups[@]}" --arm "$arm" \
    --support "$OUT/results/support_changes.tsv" \
    --events "$OUT/results/indel_events.tsv" --out "$OUT/results"
}

step_split_reads() {
  scripts
  "$PYTHON" split_read_junctions.py --samples "$OUT/work/irma_runs.tsv" \
    --positions "$OUT/results/error_positions.tsv" \
    --out "$OUT/results/split_read_junctions.tsv"
}

step_errors() {
  scripts
  local name labels=() label prefix
  name=$(dataset_get name)
  while IFS=$'\t' read -r label prefix; do
    labels+=("$label=$prefix")
  done < <(settings_list "groups.$name" label,group)
  "$PYTHON" error_types.py --samples "$OUT/work/irma_runs.tsv" \
    --groups "$OUT/work/samples_groups.tsv" \
    --arm "$(settings_get deletion_cutting_arm)" \
    --support "$OUT/results/support_changes.tsv" \
    --info "$OUT/run_info/samples.tsv" --labels "${labels[@]}" \
    --out "$OUT/results" \
    $([ -f "$OUT/results/split_read_junctions.tsv" ] &&
      echo --extra-junctions "$OUT/results/split_read_junctions.tsv") \
    $([ -f "$OUT/results/part_depth.tsv" ] &&
      echo --part-depth "$OUT/results/part_depth.tsv")
  "$PYTHON" error_counts.py --dir "$OUT/results"
}

step_part_depth() {
  scripts
  "$PYTHON" part_depth.py --samples "$OUT/work/irma_runs.tsv" \
    --positions "$OUT/results/error_positions.tsv" \
    --arm "$(settings_get deletion_cutting_arm)" \
    --out "$OUT/results/part_depth.tsv" --jobs "$JOBS"
}

step_allele_weight() {
  scripts
  "$PYTHON" allele_weight.py --samples "$OUT/work/irma_runs.tsv" \
    --positions "$OUT/results/error_positions.tsv" --out "$OUT/results" \
    --jobs "$JOBS"
  "$PYTHON" allele_weight_summary.py --dir "$OUT/results"
}

step_priming() {
  scripts
  dataset_samples sample,flucut_dir > "$OUT/work/flucut_runs.tsv"
  "$PYTHON" priming_sites.py --samples "$OUT/work/flucut_runs.tsv" \
    --arm "$(settings_get internal_priming_arm)" --out "$OUT/results"
  "$PYTHON" deletion_depth.py --samples "$OUT/work/flucut_runs.tsv" \
    --arm "$(settings_get deletion_cutting_arm)" \
    --out "$OUT/results/deletion_depth.tsv"
}

step_site() {
  scripts
  local sites=() gene residue
  dataset_samples sample group > "$OUT/work/groups.tsv"
  while IFS=$'\t' read -r gene residue; do
    sites+=("$gene:$residue")
  done < <(settings_list sites gene,residue)
  "$PYTHON" site_outcomes.py \
    --attributed "$OUT/results/attributed_changes.tsv" \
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
