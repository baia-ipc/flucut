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
# processed_dir (the classifier's reads and summary, in classifier/); and
# the resources listed_sites (read_classification_vs_mapping's
# results/sites/listed_sites.tsv), consensus_changes (the consensus
# positions that differ between the arms of each pair) and
# classifier_reference_panel (the references the sites are placed on).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(map pileup)

study_requirements() {
  dataset_require sample,irma_untrimmed_dir,processed_dir \
    listed_sites,consensus_changes,classifier_reference_panel
}

samples_table() {
  { echo -e "sample\tirma_untrimmed_dir\tprocessed_dir"
    dataset_samples sample,irma_untrimmed_dir,processed_dir; } \
    > "$OUT/work/samples.tsv"
}

step_map() {
  samples_table
  "$PYTHON" "$STUDY_DIR/scripts/map_sites.py" "$OUT/work/samples.tsv" \
    "$(dataset_get resources.listed_sites)" \
    "$(dataset_get resources.consensus_changes)" \
    "$(dataset_get resources.classifier_reference_panel)" "$OUT/results"
}

step_pileup() {
  samples_table
  "$PYTHON" "$STUDY_DIR/scripts/pileup_sites.py" -j "$JOBS" \
    "$OUT/work/samples.tsv" "$(dataset_get resources.listed_sites)" \
    "$(dataset_get resources.classifier_reference_panel)" "$OUT/results"
}

study_main "$@"
