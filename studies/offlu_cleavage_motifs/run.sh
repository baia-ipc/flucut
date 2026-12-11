#!/bin/bash
# Which of the cleavage-site motifs listed by OFFLU the reads of each
# sample carry: flucut on the samples of a dataset, and for each the
# motif over the wider window (the 20 residues before the fusion
# peptide) with what the list says of it (see README.md).
#
# Usage:
#   run.sh <dataset.yaml> <output-dir> [step ...]
#
#   flucut   flucut on the reads of every sample; the cleavage-site part
#            of its summary is kept in results/sites/<sample>/
#   listing  results/listing.tsv (one row per sample) and
#            results/listing_summary.tsv (the samples by what the list
#            says of their motif and by subtype)
#
# The dataset gives sample and reads_1, and optionally reads_2 and
# flucut_options. The flucut program is bin/flucut of the repository, or
# FLUCUT; it must be a build which has the list of motifs.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(flucut listing)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

# flucut on one sample, as a laboratory would run it; only the
# cleavage-site part of the summary is kept
run_one() {
  local sample=$1 reads_1 reads_2 extra site
  site=$OUT/results/sites/$sample/cleavage_site.json
  [ -s "$site" ] && { echo "$sample: read already"; return 0; }
  IFS=$'\t' read -r _ reads_1 reads_2 extra < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  reads_2=$(nodash "$reads_2")
  extra=$(nodash "$extra")
  local work=$OUT/work/flucut/$sample
  rm -rf "$work"
  mkdir -p "$work" "$(dirname "$site")"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$work" -L "$work.log" $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  find "$work" -name '*.fastq.gz' -delete
  "$PYTHON" "$STUDY_DIR/../cleavage_site_verdicts/scripts/site_json.py" \
    "$work/flucut_summary.json" "$site"
  echo "$sample: read"
}
export -f run_one nodash

step_flucut() {
  dataset_samples sample,reads_1 reads_2,flucut_options |
    awk -F'\t' -v OFS='\t' '{ NF = 4; for (i = 1; i <= 4; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
}

step_listing() {
  "$PYTHON" "$STUDY_DIR/scripts/listing_table.py" "$OUT/results"
}

study_main "$@"
