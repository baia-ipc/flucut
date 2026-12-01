#!/bin/bash
# Deletion junction features: the junctions of the reads with an internal
# deletion, from the per-read tables of the mapping check, with three
# features that bear on their origin, each against a null: recurrence
# across samples, runs and libraries; microhomology at the breakpoints;
# distance of the breakpoints to the internal and terminal priming sites
# (see README.md). Nothing is mapped and flucut is not run.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   samples     results/samples.tsv: the samples and the paths of their inputs
#   extract     the amplicons with a deletion, from each per-read table
#               (work/read_junctions/; the slow step)
#   junctions   the junctions of each sample with their features and nulls,
#               the recurrence, the library pairs, the junction table
#   summary     the three distributions against their nulls, and
#               feature_summary.tsv
#   figures     results/figures/
#   provenance  results/provenance.tsv: the builds and files behind the inputs
#
# The dataset gives, per sample: sample, classifier_dir,
# irma_uncut_dir (IRMA on the trimmed reads with the deletion reads
# left whole, which is the assembly whose junctions are read here) and,
# optionally, run, barcode and mixed_with; the isolates of each sample
# (isolates.tsv); and the resources internal_sites and recurrent_sites
# (the internal priming sites of the mapping, per sample and merged over
# the samples: read_classification_vs_mapping).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(samples extract junctions summary figures provenance)

study_requirements() {
  dataset_require sample,classifier_dir,irma_uncut_dir \
      internal_sites,recurrent_sites
}

scripts() { cd "$STUDY_DIR/scripts"; }
s() { settings_get "$1"; }
list() { settings_get "$1" | tr ' ' ,; }

step_samples() {
  scripts
  "$PYTHON" junction_samples.py "$OUT/results/samples.tsv"
}

step_extract() {
  local sample classifier out
  scripts
  "$PYTHON" -c '
import sys
from junction_files import read_samples
for r in read_samples(sys.argv[1]).itertuples():
  print(r.sample_id, r.classifier_dir, sep="\t")' "$OUT/results/samples.tsv" |
    while IFS=$'\t' read -r sample classifier; do
      out=$OUT/work/read_junctions/$sample.tsv.gz
      [ -s "$out" ] || printf '%s\t%s\n' "$classifier" "$out"
    done |
    xargs -r -P "$JOBS" -L 1 ./extract_read_junctions.sh
  echo "extracted: $(find "$OUT/work/read_junctions" -name '*.tsv.gz' |
    wc -l) samples"
}

step_junctions() {
  scripts
  "$PYTHON" build_junctions.py --samples "$OUT/results/samples.tsv" \
    --reads "$OUT/work/read_junctions" \
    --sites "$(dataset_get resources.internal_sites)" \
    --recurrent-sites "$(dataset_get resources.recurrent_sites)" \
    --cluster-tolerance "$(s cluster_tolerance)" \
    --site-min-reads "$(s site_min_reads)" \
    --site-max-mismatches "$(s site_max_mismatches)" \
    --recurrent-site-min-samples "$(s recurrent_site_min_samples)" \
    --null-draws "$(s null_draws)" --null-min-reads "$(s table_min_reads)" \
    --seed "$(s seed)" --jobs "$JOBS" \
    --work "$OUT/work" --out "$OUT/results/by_sample"
  "$PYTHON" junction_tables.py --samples "$OUT/results/samples.tsv" \
    --junctions "$OUT/results/by_sample" \
    --recurrence-tolerance "$(s recurrence_tolerance)" \
    --recurrence-tolerances "$(list recurrence_tolerances)" \
    --recurrence-min-reads "$(s recurrence_min_reads)" \
    --table-min-reads "$(s table_min_reads)" \
    --proximal-distance "$(s proximal_distance)" \
    --null-draws "$(s null_draws)" --seed "$(s seed)" \
    --work "$OUT/work" --out "$OUT/results"
}

step_summary() {
  scripts
  "$PYTHON" feature_summary.py --samples "$OUT/results/samples.tsv" \
    --work "$OUT/work" --sites "$(dataset_get resources.internal_sites)" \
    --site-min-reads "$(s site_min_reads)" \
    --site-max-mismatches "$(s site_max_mismatches)" \
    --recurrence-tolerance "$(s recurrence_tolerance)" \
    --recurrence-tolerances "$(list recurrence_tolerances)" \
    --recurrence-min-reads "$(s recurrence_min_reads)" \
    --table-min-reads "$(s table_min_reads)" \
    --proximal-distance "$(s proximal_distance)" --out "$OUT/results"
}

step_figures() {
  scripts
  "$PYTHON" junction_figures.py --results "$OUT/results"
}

step_provenance() {
  scripts
  "$PYTHON" junction_provenance.py "$OUT/results/samples.tsv" \
    "$(dataset_get resources.internal_sites)" \
    "$(dataset_get resources.recurrent_sites)" \
    "$OUT/results/provenance.tsv"
}

study_main "$@"
