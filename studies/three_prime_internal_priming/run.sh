#!/bin/bash
# Internal priming at the 3' end of the reads: the 3' priming sites of
# the mapping set on the coordinates of the IRMA consensus without
# trimming, the consensus changes of trimming that lie at a site, and the
# reads that end at the sites found in most samples, against the reads that
# span them (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   map      the 3' sites on the consensus coordinates, and the consensus
#            changes of trimming at a site (results/sites_3p_mapped.tsv,
#            consensus_changes_near_3p_sites.tsv, overlap_summary.tsv)
#   pileup   the base counts of the reads ending at each recurrent site
#            and of the reads spanning it (results/recurrent_3p_*.tsv)
#
# The dataset gives, per sample: sample, irma_untrimmed_dir and
# classifier_dir (the classifier's reads, summary and references, on which
# the sites lie); and the resources listed_sites
# (read_classification_vs_mapping's results/sites/listed_sites.tsv) and
# consensus_changes (the consensus positions that differ between the arms
# of each pair).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(map pileup)

study_requirements() {
  dataset_require sample,irma_untrimmed_dir,classifier_dir \
    listed_sites,consensus_changes
}

samples_table() {
  { echo -e "sample\tirma_untrimmed_dir\tclassifier_dir"
    dataset_samples sample,irma_untrimmed_dir,classifier_dir; } \
    > "$OUT/work/samples.tsv"
}

step_map() {
  samples_table
  "$PYTHON" "$STUDY_DIR/scripts/map_sites.py" "$OUT/work/samples.tsv" \
    "$(dataset_get resources.listed_sites)" \
    "$(dataset_get resources.consensus_changes)" "$OUT/results"
}

step_pileup() {
  samples_table
  "$PYTHON" "$STUDY_DIR/scripts/pileup_sites.py" -j "$JOBS" \
    "$OUT/work/samples.tsv" "$(dataset_get resources.listed_sites)" \
    "$OUT/results"
}

study_main "$@"
