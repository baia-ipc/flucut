#!/bin/bash
# Trimmed consensus: what trimming with flucut, and leaving out the read
# pairs of genomes with an internal deletion, change in the IRMA
# consensus of each sample; and what flucut reports when trimming (see
# README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   trim     flucut on each sample (work/trim/<sample>/), then its trimmed
#            reads without the pairs of which a read is in the class
#            deletion (work/reads/<sample>/); flucut's reports in
#            results/flucut/<sample>/ and its tables in results/
#   irma     IRMA (module FLU) on the raw, the trimmed and the
#            deletion-free reads of each sample, one run at a time;
#            the consensus in results/consensus/<sample>/<set>/. IRMA on
#            the raw reads does not depend on flucut: with
#            REUSE_IRMA_RAW=<earlier output directory>, its run of a
#            sample is copied instead of made again, if it is IRMA 1.4.0,
#            module FLU, and saw as many reads as the sample's files hold
#            (results/irma_raw_reused.tsv says, per sample, what was
#            checked and whether it was reused)
#   compare  the consensus of the trimmed reads against that of the raw
#            reads, and of the deletion-free reads against the trimmed
#            (results/consensus_segments.tsv, consensus_differences.tsv)
#
# The dataset gives, per sample: sample, reads_1, reads_2 (paired reads)
# and, optionally, flucut_options; and the program irma.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim irma compare)
SETS=(raw trimmed no_deletions)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1,reads_2
}

samples() { dataset_samples sample; }

trim_one() {  # <sample> <reads_1> <reads_2> [<options>]
  local sample=$1 r1=$2 r2=$3 options=${4:-}
  local out=$OUT/work/trim/$sample reads=$OUT/work/reads/$sample
  local res=$OUT/results/flucut/$sample
  rm -rf "$out" "$reads" "$res"
  mkdir -p "$out" "$reads" "$res" "$OUT/logs/flucut"
  # shellcheck disable=SC2086
  "$FLUCUT" $options -j "$THREADS" -v -L "$out/flucut.log" -o "$out" \
    "$r1" "$r2" > "$OUT/logs/flucut/$sample.log" 2>&1
  ln -s "$r1" "$reads/raw_1.fastq.gz"
  ln -s "$r2" "$reads/raw_2.fastq.gz"
  ln -s "$out/$(trimmed_name "$r1").fastq.gz" "$reads/trimmed_1.fastq.gz"
  ln -s "$out/$(trimmed_name "$r2").fastq.gz" "$reads/trimmed_2.fastq.gz"
  "$PYTHON" "$STUDY_DIR/scripts/drop_deletion_pairs.py" \
    "$reads/trimmed_1.fastq.gz" "$reads/trimmed_2.fastq.gz" \
    "$reads/no_deletions" > "$res/no_deletions_counts.tsv"
  cp "$out"/flucut_summary.json "$out"/flucut_report.html \
    "$out"/summary.tsv "$out"/lengths.tsv "$out"/flucut.log "$res/"
}

# the name of the reads flucut writes for an input file
trimmed_name() { basename "$1" | sed -E 's/\.(fastq|fq)(\.gz)?$//'; }
export -f trim_one trimmed_name

step_trim() {
  dataset_samples sample,reads_1,reads_2 flucut_options |
    awk -F'\t' '{ print $1, $2, $3, "\"" $4 "\"" }' |
    xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _ ||
    die "flucut failed on a sample: see $OUT/logs/flucut/"
  local args=() sample
  for sample in $(samples); do
    args+=("$sample=$OUT/results/flucut/$sample/flucut_summary.json")
  done
  "$PYTHON" -m studylib.flucut_tables "$OUT/results" "${args[@]}"
}

# reuse_raw <sample>: the earlier IRMA run on the raw reads of a sample
# copied into place, if it was made as this one would be; else false
reuse_raw() {
  local sample=$1 prev=$REUSE_IRMA_RAW/work/irma/$1/raw v m o1 o2 n1 n2 ok=no
  local out=$OUT/work/irma/$sample/raw res=$OUT/results/consensus/$sample/raw
  v=$(awk -F'\t' '$2 == "VERSION" { print $3 }' \
        "$prev/logs/run_info.txt" 2>/dev/null)
  m=$(awk -F'\t' '$2 == "MODULE_CONFIG" { print $3 }' \
        "$prev/logs/run_info.txt" 2>/dev/null)
  o1=$(awk -F'\t' '$1 == "OBSERVED_RAW_READS_OR_R1" { print $2 }' \
         "$prev/logs/QC_log.txt" 2>/dev/null)
  o2=$(awk -F'\t' '$1 == "OBSERVED_R2_READS" { print $2 }' \
         "$prev/logs/QC_log.txt" 2>/dev/null)
  n1=$(gzip -dc "$OUT/work/reads/$sample/raw_1.fastq.gz" \
         | awk 'END { print NR / 4 }')
  n2=$(gzip -dc "$OUT/work/reads/$sample/raw_2.fastq.gz" \
         | awk 'END { print NR / 4 }')
  [ "$v" = 1.4.0 ] && [ "$m" = FLU ] &&
    [ "$o1" = "$n1" ] && [ "$o2" = "$n2" ] &&
    ls "$prev"/*.fasta > /dev/null 2>&1 && ok=yes
  [ -s "$OUT/results/irma_raw_reused.tsv" ] ||
    printf 'sample\tearlier_run\tversion\tmodule\tobserved_r1\treads_r1\t'\
'observed_r2\treads_r2\treused\n' \
      > "$OUT/results/irma_raw_reused.tsv"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$prev" "$v" "$m" \
    "$o1" "$n1" "$o2" "$n2" "$ok" >> "$OUT/results/irma_raw_reused.tsv"
  [ "$ok" = yes ] || return 1
  rm -rf "$out" "$res"
  mkdir -p "$(dirname "$out")" "$res"
  cp -a "$prev" "$out"
  cp "$out"/*.fasta "$res/"
  cp "$out"/tables/READ_COUNTS.txt "$res/" 2> /dev/null || true
}

irma_one() {  # <sample> <set>
  local sample=$1 set=$2 irma out res config
  if [ "$set" = raw ] && [ -n "${REUSE_IRMA_RAW:-}" ] \
      && reuse_raw "$sample"; then
    echo "IRMA on the raw reads of $sample reused from $REUSE_IRMA_RAW"
    return
  fi
  irma=$(dataset_tool irma)
  out=$OUT/work/irma/$sample/$set
  res=$OUT/results/consensus/$sample/$set
  rm -rf "$out" "$res"
  mkdir -p "$(dirname "$out")" "$res" "$OUT/logs/irma" "$OUT/work/irma_tmp"
  config=$OUT/work/irma_tmp/config
  printf 'TMP=%s\n' "$OUT/work/irma_tmp" > "$config"
  NSLOTS=$THREADS "$irma" FLU "$OUT/work/reads/$sample/${set}_1.fastq.gz" \
    "$OUT/work/reads/$sample/${set}_2.fastq.gz" "$out" -c "$config" \
    > "$OUT/logs/irma/${sample}_$set.log" 2>&1 || true
  cp "$out"/*.fasta "$res/" 2> /dev/null || true
  cp "$out"/tables/READ_COUNTS.txt "$res/" 2> /dev/null || true
  ls "$res"/*.fasta > /dev/null 2>&1 ||
    echo "IRMA wrote no consensus: $sample $set" >&2
}

step_irma() {
  local sample set
  rm -f "$OUT/results/irma_raw_reused.tsv"
  for sample in $(samples); do
    for set in "${SETS[@]}"; do
      echo "IRMA: $sample $set"
      irma_one "$sample" "$set"
    done
  done
}

step_compare() {
  # shellcheck disable=SC2046
  "$PYTHON" "$STUDY_DIR/scripts/compare_consensus.py" \
    "$OUT/results/consensus" "$OUT/results" $(samples)
}

study_main "$@"
