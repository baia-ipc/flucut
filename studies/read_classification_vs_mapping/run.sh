#!/bin/bash
# Read classification against mapping: the origin flucut gives each read
# end and each read without aligning, against the origin found by
# mapping the read (the mapping check), from the stored outputs of a
# processed dataset; nothing is mapped and flucut is not run (see
# README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   summaries   per-sample tables and figures from the sample summaries:
#               samples.tsv, counts, priming sites, segments, the reads of
#               each kind IRMA assembled, the measures and their summaries
#   end_calls   every amplicon end with both calls and their distances
#               from the terminus, per sample (the slow step)
#   check       the counts recomputed from the end calls against those of
#               the summaries
#   precision   precision, recall and F1 with run-bootstrap intervals, the
#               condensed confusion matrix, the window sweep, the per-site
#               distribution, the sites flucut misses and the internal
#               calls the mapping cannot confirm, with their figures
#   manuscript  the tables as LaTeX and the precision and recall as one
#               data file (results/manuscript/)
#   provenance  the builds and settings behind the stored outputs
#   previous    the main measures next to those of previous_results/ (the
#               run this one replaced, if the output folder holds one), and
#               the complete amplicons by segment
#
# The dataset gives, per sample: sample, flucut_dir, processed_dir
# (sample-runner's sample folder: classifier/, predictions/, irma_comparison/)
# and, optionally, irma_untrimmed_dir (the probes at missed sites), label,
# role, host, reads_source and subset.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(summaries end_calls check precision manuscript provenance previous)

study_requirements() {
  dataset_require sample,flucut_dir,processed_dir
}

scripts() { cd "$STUDY_DIR/scripts"; }

builtin_references() {
  local refs
  refs=$(settings_get builtin_references)
  eval echo "$refs"    # the settings may name ~ or $XDG_CACHE_HOME
}

step_summaries() {
  local r=$OUT/results
  scripts
  mkdir -p "$r/figures"
  "$PYTHON" sample_table.py "$r/samples.tsv"
  "$PYTHON" count_tables.py "$r"
  "$PYTHON" priming_site_tables.py "$r"
  "$PYTHON" segment_table.py "$r/segments.tsv"
  "$PYTHON" irma_table.py "$r/irma_reads_by_kind.tsv" \
    "$r/irma_reads_by_kind_pooled.tsv"
  "$PYTHON" sample_measures.py "$r"
  "$PYTHON" summarise.py "$r"
  "$PYTHON" figures.py "$r"
}

step_end_calls() {
  local r=$OUT/results fasta
  scripts
  # the reference files named in the summaries: the classifier's, and
  # flucut's own (its summary names the file it placed the reads on)
  mapfile -t fasta < <("$PYTHON" -c '
import json, os, summaries
files = set()
for row, s in summaries.load_summaries():
    files.add(s["inputs"]["references"])
    with open(os.path.join(row["flucut_dir"], "flucut_summary.json")) as f:
        own = (json.load(f).get("references") or {}).get("file")
    if own:
        files.add(own)
print("\n".join(sorted(files)))')
  mkdir -p "$r/window_sweep"
  "$PYTHON" flucut_references.py "$REPO/eval-tools/amplicon-classifier" \
    "$r/window_sweep/flucut_references.tsv" "${fasta[@]}"
  "$PYTHON" end_calls.py -j "$THREADS" \
    "$r/window_sweep/flucut_references.tsv" "$r/end_calls"
}

step_check() {
  scripts
  "$PYTHON" check_end_calls.py "$OUT/results"
}

step_precision() {
  local r=$OUT/results run_set
  scripts
  "$PYTHON" precision_recall.py "$r"
  "$PYTHON" window_sweep.py "$r"
  "$PYTHON" site_distribution.py "$r"
  "$PYTHON" unconfirmed_calls.py "$r"
  run_set=$(cut -f1 "$r/window_sweep/flucut_references.tsv" | sed -n 2p)
  "$PYTHON" missed_sites.py "$r" "run=$run_set" \
    "builtin=$(builtin_references)"
  "$PYTHON" figures_precision.py "$r"
}

step_manuscript() {
  scripts
  "$PYTHON" manuscript_files.py "$OUT/results"
}

step_provenance() {
  scripts
  "$PYTHON" provenance.py "$OUT/results" "$(builtin_references)"
}

step_previous() {
  scripts
  if [ -d "$OUT/previous_results/results" ]; then
    "$PYTHON" compare_with_previous.py "$OUT/results" \
      "$OUT/previous_results/results"
  else
    echo "no previous_results/ in $OUT: nothing to compare"
  fi
}

study_main "$@"
