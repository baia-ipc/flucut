#!/bin/bash
# Consensus recount by read class: the positions where the consensus of
# all reads differs from that of the 5' terminal reads only, recounted from
# IRMA's alignment without the deletion reads whose junction lies near a
# primer, and the alleles and two-position haplotypes of each read class
# there (see README.md). Nothing is mapped, assembled or trimmed.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   recount   results/consensus_recount.tsv, haplotype_pairs.tsv
#   summary   results/consensus_recount_summary.tsv, read_class_summary.tsv
#
# The dataset gives, per sample: sample, irma_uncut_dir (IRMA on all
# the trimmed reads, the deletion reads left whole),
# irma_full_templates_dir (IRMA on the 5' terminal reads only) and
# flucut_classes_dir (flucut's reads by class); and the
# resources consensus_changes (the changed positions of each pair of
# assemblies) and deletion_junctions (the by_sample directory of
# deletion_junction_features).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(recount summary)

study_requirements() {
  dataset_require \
    sample,irma_uncut_dir,irma_full_templates_dir,flucut_classes_dir \
    consensus_changes,deletion_junctions
}

scripts() { cd "$STUDY_DIR/scripts"; }
list() { settings_get "$1" | tr ' ' ,; }

step_recount() {
  scripts
  "$PYTHON" recount_reads.py \
    --changes "$(dataset_get resources.consensus_changes)" \
    --pair "$(settings_get pair)" \
    --junctions "$(dataset_get resources.deletion_junctions)" \
    --proximal-distances "$(list proximal_distances)" \
    --proximal-distance "$(settings_get proximal_distance)" \
    --min-support "$(settings_get min_support)" \
    --min-ambig "$(settings_get min_ambig)" \
    --jobs "$JOBS" --out "$OUT/results"
}

step_summary() {
  scripts
  "$PYTHON" recount_summary.py \
    --proximal-distances "$(list proximal_distances)" \
    --proximal-distance "$(settings_get proximal_distance)" \
    --out "$OUT/results"
}

study_main "$@"
