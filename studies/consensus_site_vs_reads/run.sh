#!/bin/bash
# Consensus site against the reads: how the consensus of two or more
# assemblies of a sample reads at one site of a gene, and what the reads
# of each of flucut's classes carry there (see README.md). The site is
# found by the conserved peptide that follows it, named in the settings
# file. Nothing is assembled and flucut is not run; only the reads of
# each class are mapped to the consensus of the first arm.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   consensus  the site in the consensus of each arm, what IRMA called
#              around it, and the deletion junctions of the sample
#   reads      the site in the reads of each class (minimap2; the slow
#              step: JOBS samples at a time, THREADS threads each)
#   tables     the tables of the run, from the per-sample tables
#   summary    results/summary.tsv: the measured quantities
#   figures    results/figures/
#
# The dataset gives, per sample: sample, the IRMA directory of each arm
# (the settings name the columns), flucut_classes_dir (the reads flucut
# wrote by class, with its summary.tsv) and classifier_dir (the output of
# the amplicon classifier: its classifier_summary.json gives the deletion
# junctions and its references.fasta the references they are given on).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(consensus reads tables summary figures)

study_requirements() {
  dataset_require sample,flucut_classes_dir,classifier_dir
  local column
  for column in $(settings_list arms directory); do
    dataset_require "$column"
  done
}

study_setup() {
  # the minimap2 of the environment, unless another is given
  MINIMAP2=${MINIMAP2:-$(dirname "$PYTHON")/minimap2}
  command -v "$MINIMAP2" > /dev/null || MINIMAP2=minimap2
  export MINIMAP2
}

scripts() { cd "$STUDY_DIR/scripts"; }

samples() { dataset_samples sample; }

step_consensus() {
  scripts
  samples | xargs -r -P "$JOBS" -L 1 "$PYTHON" sample_consensus.py
}

step_reads() {
  scripts
  samples | xargs -r -P "$JOBS" -L 1 "$PYTHON" site_in_reads.py
}

step_tables() {
  scripts
  "$PYTHON" collect_tables.py
}

step_summary() {
  scripts
  "$PYTHON" summary.py
}

step_figures() {
  scripts
  "$PYTHON" figures.py
}

study_main "$@"
