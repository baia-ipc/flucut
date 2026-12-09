#!/bin/bash
# Priming site codon: at one internal priming site, the codon in the
# reads primed there and in the reads spanning it, the read starts at
# the site against the rest of the reference, and the codon of the IRMA
# consensus before trimming, after trimming and after removing only the
# internal primers, run by run (see README.md).
# flucut is not run and nothing is assembled: the evaluation maps the
# untrimmed and the trimmed reads the dataset gives, and reads its IRMA
# runs.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   map        the untrimmed and the trimmed reads of each sample mapped
#              to the reference of the site with its codon masked, the
#              codon counted by read class (results/site_reads.tsv)
#   consensus  the codon in the consensus of the three IRMA runs, and IRMA's
#              subtype (results/consensus_codon.tsv, irma_subtype.tsv)
#   tables     site_codon_by_run.tsv and site_codon_summary.tsv
#   figure     site_codon_by_run.svg
#
# The dataset gives, per sample: sample, platform, reads_1 (reads_2 for
# pairs), flucut_dir, irma_untrimmed_dir, irma_dir; and the resources
# site_reference and priming_site.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(map consensus tables figure)

study_requirements() {
  dataset_require \
    sample,platform,reads_1,flucut_dir,irma_untrimmed_dir,irma_dir \
    site_reference,priming_site
}

# the scripts' directory, with minimap2 of the environment on the PATH
# (for site-codon of amplicon-classifier)
scripts() {
  cd "$STUDY_DIR/scripts"
  PATH=$(dirname "$PYTHON"):$PATH
}

# untrimmed_reads <reads_1> [reads_2]: the files of the reads as sequenced
# (reads_1 may be a directory of FASTQ files)
untrimmed_reads() {
  local r
  for r in "$@"; do
    if [ -d "$r" ]; then ls "$r"/*.fastq "$r"/*.fastq.gz 2> /dev/null
    else echo "$r"; fi
  done
}

# trimmed_reads <flucut_dir> <reads_1> [reads_2]: the files flucut wrote,
# named as those of the reads when it was given files, otherwise (a
# directory of reads) its one or two FASTQ files
trimmed_reads() {
  local fdir=$1 r
  shift
  if [ -f "$fdir/$(basename "$1")" ]; then
    for r in "$@"; do echo "$fdir/$(basename "$r")"; done
  else
    ls "$fdir"/*.fastq.gz
  fi
}

# map_one <sample> <read set> <preset> <reads ...>: work/counts/ (a
# sample name with a / is written with _)
map_one() {
  local sample=$1 set=$2 preset=$3 out
  shift 3
  out=$OUT/work/counts/${sample//\//_}.$set.tsv
  "$SITE_CODON" -r "$REFERENCE" --codon "$CODON" --site "$SITE" \
    --window "$(settings_get primed_window)" \
    --flank "$(settings_get spanning_flank)" --preset "$preset" \
    ${PRIMER:+--primer "$PRIMER"} \
    -t "$THREADS" --sample "$sample" --read-set "$set" "$@" > "$out.part"
  mv "$out.part" "$out"
  echo "mapped: $sample $set"
}

step_map() {
  local sample platform r1 r2 fdir preset
  local -a reads
  local counts
  scripts
  mkdir -p "$OUT/work/counts"
  SITE_CODON=$REPO/eval-tools/amplicon-classifier/site-codon
  read -r REFERENCE CODON SITE PRIMER < <("$PYTHON" site_positions.py)
  [ "$PRIMER" != - ] || PRIMER=
  while IFS=$'\t' read -r sample platform r1 fdir r2; do
    preset=$(settings_get "minimap2_preset.$platform")
    mapfile -t reads < <(untrimmed_reads "$r1" ${r2:+"$r2"})
    map_one "$sample" untrimmed "$preset" "${reads[@]}" &
    mapfile -t reads < <(trimmed_reads "$fdir" "$r1" ${r2:+"$r2"})
    map_one "$sample" trimmed "$preset" "${reads[@]}" &
    while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
  done < <(dataset_samples sample,platform,reads_1,flucut_dir reads_2)
  wait
  # one table, by sample and read set
  {
    echo -e "sample\tread_set\tclass\tcodon\tstrand\treads"
    while read -r sample; do
      for set in untrimmed trimmed; do
        counts=$OUT/work/counts/${sample//\//_}.$set.tsv
        [ -s "$counts" ] || die "no counts for $sample $set (see logs/map.log)"
        tail -n +2 "$counts"
      done
    done < <(dataset_samples sample)
  } > "$OUT/results/site_reads.tsv"
}

step_consensus() {
  scripts
  "$PYTHON" consensus_codon.py > "$OUT/results/consensus_codon.tsv"
  "$PYTHON" irma_subtype.py > "$OUT/results/irma_subtype.tsv"
}

step_tables() {
  local r=$OUT/results
  scripts
  "$PYTHON" site_table.py "$r/site_reads.tsv" "$r/consensus_codon.tsv" \
    "$r/irma_subtype.tsv" > "$r/site_codon_by_run.tsv"
  "$PYTHON" site_summary.py "$r/site_codon_by_run.tsv" \
    > "$r/site_codon_summary.tsv"
}

step_figure() {
  scripts
  "$PYTHON" site_figure.py "$OUT/results/site_codon_by_run.tsv" \
    "$OUT/results/site_codon_by_run.svg"
}

study_main "$@"
