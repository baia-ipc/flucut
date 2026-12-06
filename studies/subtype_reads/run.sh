#!/bin/bash
# Subtype reads: what flucut reports about the HA and NA subtypes among
# the first reads of a sample - the reads of a second subtype (and the
# remark made when they exceed chance), and the reads whose probes vote
# for several subtypes (and the remark of a distant reference) - on
# sequenced samples, or on simulated samples whose second subtype is
# known (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   flucut     flucut on each sample: the first file of its reads, or
#              reads simulated for it and removed afterwards; its summary
#              and messages are kept (work/flucut/<sample>/)
#   collect    samples.tsv, subtype_reads.tsv, read_agreement.tsv
#   tables     the tables of every dataset (by gene, the samples with
#              reads of a second subtype, by run) and, where the second
#              subtype is known, those against it, the agreement of the
#              probes within a read and the scan of threshold rules
#   distance   where the dataset gives each sample's IRMA run and a
#              reference set (resource reference_panel): the identity of
#              the HA and NA consensus to its closest record, beside the
#              share of scattered reads
#
# The dataset gives sample and either reads_1 (sequenced) or the
# simulation of each sample (genome, minor_genome, minor_share,
# error_rate, seed, minor_seed, mix_seed, reads_per_segment, na_reads,
# with the resources genomes and genome_fastas); optionally series, run, label,
# subtype, flucut_options, irma_dir, and the resources
# flucut_references (given to flucut with -r) and reference_panel.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(flucut collect tables distance)

study_requirements() {
  require_flucut
  dataset_require sample
}

scripts() { cd "$STUDY_DIR/scripts"; }

# a list of the settings, comma-separated
settings_csv() { settings_get "$1" | tr ' ' ','; }

step_flucut() {
  scripts
  "$PYTHON" run_samples.py "$DATASET" "$FLUCUT" \
    "$REPO/eval-tools/read-simulation/read-simulation" \
    "$OUT/work/flucut" "$JOBS"
}

step_collect() {
  scripts
  "$PYTHON" collect.py "$DATASET" "$OUT/work/flucut" "$OUT/results"
}

step_tables() {
  local r=$OUT/results
  scripts
  "$PYTHON" sample_tables.py "$r"
  "$PYTHON" truth_tables.py "$r"
  "$PYTHON" agreement_tables.py "$r"
  "$PYTHON" threshold_scan.py "$r" "$(settings_csv min_excess)" \
    "$(settings_csv min_share)"
}

step_distance() {
  local panel
  if ! "$PYTHON" -m studylib.dataset check "$DATASET" --columns irma_dir \
       --resources reference_panel 2> /dev/null; then
    echo "the dataset gives no IRMA runs or no reference_panel: skipped"
    return
  fi
  panel=$(dataset_get resources.reference_panel)
  scripts
  # (minimap2 of the environment)
  PATH=$(dirname "$PYTHON"):$PATH
  "$PYTHON" consensus_identity.py "$DATASET" "$panel" \
    "$OUT/work/consensus" "$OUT/results/consensus_identity.tsv"
  "$PYTHON" reference_distance.py "$OUT/results" \
    "$(settings_csv identity_bands)" "$(settings_csv scattered_bands)"
}

study_main "$@"
