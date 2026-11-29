#!/bin/bash
# Subtype support by read class: which HA and NA subtype the reads of
# each read class of flucut support, by aligning them to a panel of
# references of every subtype (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   flucut    flucut --by-category on each sample (work/flucut/<sample>/:
#             the reads of each class, the summary)
#   map       the panel split by subtype (work/panel/), and every read
#             of each class aligned to the whole panel with its best match
#             (work/map/<sample>/<class>.best.tsv)
#   support   the HA and NA reads of each class aligned to the references
#             of one subtype at a time (results/support/<sample>/)
#   sites     the HA cleavage site read from the reads of each HA subtype
#             (results/cleavage_sites.tsv)
#   tables    best_match_by_class.tsv, subtype_support.tsv,
#             flucut_calls.tsv
#
# The dataset gives sample and reads_1, and the resource reference_panel
# (records titled with their segment and subtype, e.g. flucut's built-in
# set).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(flucut map support sites tables)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1 reference_panel
}

# the scripts' directory, with minimap2 of the environment on the PATH
scripts() {
  cd "$STUDY_DIR/scripts"
  PATH=$(dirname "$PYTHON"):$PATH
}

samples() { dataset_samples sample; }

step_flucut() {
  local sample reads out
  while IFS=$'\t' read -r sample reads; do
    out=$OUT/work/flucut/$sample
    rm -rf "$out"
    mkdir -p "$out"
    echo "flucut: $sample"
    "$FLUCUT" -q -j "$THREADS" --by-category -o "$out" -L "$out/flucut.log" \
      "$reads"
  done < <(dataset_samples sample,reads_1)
}

step_map() {
  local sample f class paf
  scripts
  "$PYTHON" split_panel.py "$(dataset_get resources.reference_panel)" \
    "$OUT/work/panel"
  cp "$(dataset_get resources.reference_panel)" "$OUT/work/panel/all.fasta"
  while read -r sample; do
    mkdir -p "$OUT/work/map/$sample"
    for f in "$OUT/work/flucut/$sample"/*.fastq.gz; do
      class=$(basename "$f" .fastq.gz)
      class=${class##*.}
      paf=$OUT/work/map/$sample/$class.paf
      echo "map: $sample $class"
      minimap2 -x map-ont -c --secondary=no -t "$THREADS" \
        "$OUT/work/panel/all.fasta" "$f" > "$paf" 2> /dev/null
      "$PYTHON" best_match.py "$OUT/work/panel/records.tsv" "$paf" \
        "${paf%.paf}.best.tsv"
    done
  done < <(samples)
}

step_support() {
  local sample f class gene
  scripts
  while read -r sample; do
    mkdir -p "$OUT/results/support/$sample"
    for f in "$OUT/work/flucut/$sample"/*.fastq.gz; do
      class=$(basename "$f" .fastq.gz)
      class=${class##*.}
      for gene in HA NA; do
        echo "support: $sample $class $gene"
        "$PYTHON" subtype_support.py \
          "$OUT/work/map/$sample/$class.best.tsv" "$f" "$gene" \
          "$OUT/work/panel" "$OUT/work/support/$sample/$class" \
          "$OUT/results/support/$sample/$class.$gene.tsv" "" "$THREADS"
      done
    done
  done < <(samples)
}

step_sites() {
  scripts
  samples > "$OUT/work/samples.txt"
  "$PYTHON" read_sites.py "$OUT/work/map" "$OUT/work/flucut" \
    "$OUT/work/samples.txt" "$(settings_get fusion_peptide)" \
    "$(settings_get site_min_reads)" "$OUT/results/cleavage_sites.tsv"
}

step_tables() {
  scripts
  samples > "$OUT/work/samples.txt"
  "$PYTHON" tables.py "$OUT/work/samples.txt" "$OUT/work/map" \
    "$OUT/results/support" "$OUT/work/flucut" "$OUT/results"
}

study_main "$@"
