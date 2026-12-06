#!/bin/bash
# Residue calls by trimming: the call of the IRMA consensus at one
# residue the primer of a library writes inside a gene, without and with
# flucut, sample by sample, with the outcome of each sample, by sample
# group (the dataset's `role`); beside it the read classes, the
# coverage and the subtype of each sample, and the genome-wide
# comparison of the two consensus sequences (see README.md).
# flucut is not run: the evaluation reads the outputs of the
# samples' processing (eval-tools/sample-runner) the dataset names.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   collect  results/summary/: the calls, the outcomes, the read classes,
#            the coverage and the whole-genome tables of all samples
#   report   results/report/flucut_report.html with its figures and tables
#   bundle   results/report/flucut_report.zip: the report with the run
#            reports it links to, to send it
#
# The dataset gives, per sample: sample, run, barcode, role, host,
# selection, reads_source, reads_1, flucut_dir, classifier_dir,
# predictions_dir, irma_comparison_dir, site_dir, consensus_dir, irma_dir,
# irma_untrimmed_dir, log_dir; the resources
# sample_sheet_manifest, sample_sheet_skipped, classifier_reference_panel
# (and, optional, run_reports); pipeline.site and processed_with.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(collect report bundle)

study_requirements() {
  local columns=sample,run,barcode,role,host,selection,reads_source,reads_1
  columns+=,flucut_dir,classifier_dir,predictions_dir,irma_comparison_dir
  columns+=,site_dir,consensus_dir,irma_dir,irma_untrimmed_dir,log_dir
  dataset_require "$columns" \
    sample_sheet_manifest,sample_sheet_skipped,classifier_reference_panel
}

# the scripts' directory, with the packages of sample-runner importable
study_setup() {
  export REPO
  export PYTHONPATH=$REPO/eval-tools/sample-runner:$PYTHONPATH
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_collect() {
  local s=$OUT/results/summary
  scripts
  mkdir -p "$s"
  "$PYTHON" collect_results.py "$s"
  "$PYTHON" collect_consensus.py "$s"
}

step_report() {
  scripts
  "$PYTHON" make_report.py "$OUT/results/summary" "$OUT/results/report"
}

step_bundle() {
  local r=$OUT/results/report
  scripts
  "$PYTHON" bundle_report.py "$r/flucut_report.html" "$r/flucut_report.zip"
}

study_main "$@"
