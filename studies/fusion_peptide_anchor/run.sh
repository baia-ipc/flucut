#!/bin/bash
# Fusion-peptide anchor: how specific the anchor flucut finds the
# cleavage site with is, over panels of haemagglutinin records. No reads
# are measured here; the panels are sequences (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   scan     flucut over each panel, reading its report of the anchors:
#            results/anchors.tsv (one row per panel) and
#            results/anchor_records.tsv (the records it has something to
#            say about)
#   misses   results/anchor_misses.tsv: what the records without the
#            fusion peptide carry in its place
#
# The dataset gives, per panel: sample (the name of the panel) and
# panel_path (a FASTA of haemagglutinin records).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(scan misses)

study_requirements() {
  require_flucut
  dataset_require sample,panel_path
}

step_scan() {
  dataset_samples sample,panel_path > "$OUT/work/panels.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/anchor_scan.py" "$OUT/work/panels.tsv" \
    "$OUT/results" "$OUT/work/scan" "$OUT/logs/scan" \
    "$REPO/testdata/reads.fastq"
}

step_misses() {
  "$PYTHON" "$STUDY_DIR/scripts/anchor_misses.py" "$OUT/work/panels.tsv" \
    "$OUT/results"
}

study_main "$@"
