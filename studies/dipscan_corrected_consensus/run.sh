#!/bin/bash
# DIPScan-corrected consensus: the consensus of three arms (IRMA on the
# raw reads, that consensus corrected by DIPScan, IRMA on the reads of
# flucut without the deletion category), scored against the truth on
# simulated reads, and compared with each other and with published
# deletion labels on real reads (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   irma_before  arm irma_before: IRMA on the raw reads of each sample
#   dipscan      arm dipscan: DIPScan on the reads of all samples, with the
#                irma_before consensus to correct (the segments DIPScan
#                corrects replace those of irma_before)
#   flucut       flucut on the reads of each sample, by category
#   irma_after   arm irma_after: IRMA on the reads of flucut without the
#                deletion category
#   score        the consensus of each arm scored against the truth (a
#                dataset with the resource truth_genomes)
#   compare      the three consensus sequences compared column by column;
#                against the published deletion labels (a dataset with
#                the resource labels)
#   summary      the tables by arm and mixture band and by sample, the
#                failures and the time of each step
#
# Each step skips what exists. A sample on which IRMA or DIPScan fails is
# recorded (results/tables/failures.tsv) and left out of that arm.
#
# The dataset gives, per sample: sample, subtype, reads_1, reads_2 and
# reference_path (the reference genome DIPScan maps to); optionally
# irma_before_dir and irma_after_dir (an IRMA run made elsewhere, read
# and not made again) and label (the name of the sample in the resource
# labels); with the resource truth_genomes also genome and mixture (% of
# the reads from the genome with the deletion); the programs irma,
# dipscan, dipscan_config, nextflow and java_home.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(irma_before dipscan flucut irma_after score compare summary)

study_requirements() {
  dataset_require sample,subtype,reads_1,reads_2,reference_path "" \
    irma,dipscan,dipscan_config,nextflow,java_home
  if has_resource truth_genomes; then
    dataset_require sample,genome,mixture truth_genomes
  fi
  require_flucut
}

has_resource() { dataset_get "resources.$1" > /dev/null 2>&1; }

# work/samples.tsv: the samples with the columns of the dataset
study_setup() {
  {
    echo -e "sample\tsubtype\treads_1\treads_2\treference\tgenome\t\
mixture\tlabel\tirma_before_dir\tirma_after_dir"
    dataset_samples sample,subtype,reads_1,reads_2,reference_path \
      genome,mixture,label,irma_before_dir,irma_after_dir
  } > "$OUT/work/samples.tsv"
  IRMA_TMP=${IRMA_TMP:-$OUT/work/irma_tmp}
  export IRMA_TMP
  cd "$STUDY_DIR/scripts"
}

samples() { tail -n +2 "$OUT/work/samples.tsv" | cut -f1; }

# field <sample> <column> of work/samples.tsv
field() {
  awk -F'\t' -v s="$1" -v c="$2" 'NR == 1 { for (i = 1; i <= NF; i++)
    if ($i == c) n = i } NR > 1 && $1 == s { print $n }' \
    "$OUT/work/samples.tsv"
}

each() {  # run a function on every sample, JOBS at a time
  samples | xargs -P "$JOBS" -I{} bash -c "$1 {}" ||
    die "$1 failed on a sample: see $OUT/logs/"
}

# the reason a step failed on a sample (the sample is left out)
fail() {  # <step> <sample> <message>
  mkdir -p "$OUT/work/failures/$1"
  echo "$3" > "$OUT/work/failures/$1/$2.txt"
  echo "$1 failed: $2 ($3)" >&2
}

# a flucut output is finished when its summary says it is no longer
# running
flucut_done() {
  [ -s "$1/flucut_summary.json" ] &&
    grep -q '"running": false' "$1/flucut_summary.json"
}

# the reads of flucut without the category left out, R1 and R2 in the
# same order: after_reads <sample> <R1 out> <R2 out>
after_reads() {
  local dir=$OUT/work/flucut/$1 left b1 b2 f r2
  left=$(settings_get left_out_category)
  # flucut names the files of a read file <name>.<category>.fastq.gz
  b1=$(basename "$(field "$1" reads_1)" .fastq.gz)
  b2=$(basename "$(field "$1" reads_2)" .fastq.gz)
  : > "$2"; : > "$3"
  for f in "$dir/$b1".*.fastq.gz; do
    [[ $f == *".$left.fastq.gz" ]] && continue
    r2=$dir/$b2.${f#"$dir/$b1."}
    cat "$f" >> "$2"
    cat "$r2" >> "$3"
  done
}

# IRMA on one sample, arm before (the raw reads) or after (the reads
# of flucut); then its consensus as a FASTA file
irma_one() {
  local sid=$1 arm=$2 r1 r2 out part log cons irma
  out=$OUT/work/irma_$arm/$sid
  cons=$OUT/results/consensus/irma_$arm/$sid.fasta
  [ -s "$cons" ] && return 0
  rm -f "$OUT/work/failures/irma_$arm/$sid.txt"
  # an IRMA run given by the dataset is read, not made
  [ -z "$(field "$sid" "irma_${arm}_dir")" ] ||
    out=$(field "$sid" "irma_${arm}_dir")
  if [ ! -d "$out" ]; then
    irma=$(dataset_tool irma)
    part=$OUT/work/irma_running/$arm/$sid
    log=$OUT/logs/irma_$arm/$sid.log
    mkdir -p "$(dirname "$part")" "$(dirname "$log")" "$IRMA_TMP" \
      "$(dirname "$out")"
    if [ "$arm" = before ]; then
      r1=$(field "$sid" reads_1); r2=$(field "$sid" reads_2)
    else
      flucut_done "$OUT/work/flucut/$sid" ||
        { fail "irma_$arm" "$sid" "no finished flucut output"; return 0; }
      r1=$OUT/work/reads_after/$sid.R1.fastq.gz
      r2=$OUT/work/reads_after/$sid.R2.fastq.gz
      mkdir -p "$(dirname "$r1")"
      after_reads "$sid" "$r1" "$r2"
    fi
    rm -rf "$part"
    printf 'TMP=%s\n' "$IRMA_TMP" > "$OUT/work/irma_config.sh"
    NSLOTS=$THREADS "$irma" "$(settings_get irma_module)" "$r1" "$r2" \
      "$part" --external-config "$OUT/work/irma_config.sh" \
      > "$log" 2>&1 || {
      fail "irma_$arm" "$sid" "IRMA failed (see $log)"
      rm -rf "$part"; return 0; }
    [ "$arm" = after ] && rm -f "$r1" "$r2"
    [ "$(settings_get keep_irma_intermediate)" = true ] ||
      rm -rf "$part/intermediate"
    mv "$part" "$out"
  fi
  mkdir -p "$(dirname "$cons")"
  "$PYTHON" irma_consensus.py "$out" "$(field "$sid" subtype)" \
    "$(field "$sid" reference)" "$sid" > "$cons.tmp" &&
    mv "$cons.tmp" "$cons" ||
    fail "irma_$arm" "$sid" "no consensus written"
  echo "assembled: $sid ($arm)"
}

before_one() { irma_one "$1" before; }
after_one() { irma_one "$1" after; }

step_irma_before() { each before_one; }

step_irma_after() { each after_one; }

# DIPScan on all samples with the irma_before consensus to correct
step_dipscan() {
  local launch=$OUT/work/dipscan_launch dipscan nextflow config sid cons
  local final=$OUT/work/dipscan/06_new_consensus/All_Consensus_DImasked.fasta
  rm -rf "$OUT/work/failures/dipscan"
  if [ ! -e "$final" ]; then
    dipscan=$(dataset_tool dipscan)
    nextflow=$(dataset_tool nextflow)
    config=$(dataset_tool dipscan_config)
    mkdir -p "$launch" "$OUT/logs"
    : > "$launch/samplesheet.tsv"; : > "$launch/consensus.fasta"
    for sid in $(samples); do
      cons=$OUT/results/consensus/irma_before/$sid.fasta
      [ -s "$cons" ] || continue
      printf '%s\t%s\t%s\t%s\n' "$sid" "$(field "$sid" reads_1)" \
        "$(field "$sid" reads_2)" "$(field "$sid" reference)" \
        >> "$launch/samplesheet.tsv"
      cat "$cons" >> "$launch/consensus.fasta"
    done
    # a task that fails twice is left out with its sample, not the run
    echo "process.errorStrategy = { task.attempt <= 2 ? 'retry' : 'ignore' }" \
      > "$launch/errors.config"
    # (DIPScan's STAR and BWA tasks ask for 5 processors each: at least 8)
    export JAVA_HOME DIPSCAN_CPUS=$((JOBS * THREADS > 8 ? JOBS * THREADS : 8))
    JAVA_HOME=$(dataset_tool java_home)
    (
      cd "$launch"
      PATH=$JAVA_HOME/bin:$PATH NXF_HOME=$OUT/work/nextflow_home \
        nice -n 10 "$nextflow" run "$dipscan/main.nf" -c "$config" \
        -c "$launch/errors.config" -profile standard,apptainer \
        -ansi-log false -resume --samplesheet "$launch/samplesheet.tsv" \
        --output "$OUT/work/dipscan" --consensus "$launch/consensus.fasta" \
        > "$OUT/logs/dipscan_nextflow.log" 2>&1 ||
        echo "DIPScan stopped with an error (see logs/dipscan_nextflow.log)" >&2
    )
    cp "$launch/reports/trace.txt" "$OUT/logs/dipscan_trace.txt" || true
  fi
  mkdir -p "$OUT/results/tables"
  "$PYTHON" dipscan_consensus.py "$OUT/results/consensus/irma_before" \
    "$final" "$OUT/results/consensus/dipscan" \
    "$OUT/results/tables/dipscan_segments.tsv"
  record_dipscan_failures
}

# a sample with no output in DIPScan's 04_breakpoints failed there
record_dipscan_failures() {
  local sid
  for sid in $(samples); do
    [ -s "$OUT/results/consensus/irma_before/$sid.fasta" ] || continue
    ls "$OUT"/work/dipscan/04_breakpoints/*"$sid"* > /dev/null 2>&1 ||
      fail dipscan "$sid" "no DIPScan output for the sample"
  done
}

flucut_one() {
  local sid=$1 out options
  out=$OUT/work/flucut/$sid
  [ -z "$(field "$sid" irma_after_dir)" ] || return 0
  flucut_done "$out" && return 0
  rm -f "$OUT/work/failures/flucut/$sid.txt"
  mkdir -p "$OUT/logs/flucut" "$(dirname "$out")"
  rm -rf "$out"
  options=$(settings_get flucut_options)
  # shellcheck disable=SC2086
  "$FLUCUT" $options -j "$THREADS" -o "$out" -L "$out.log" \
    "$(field "$sid" reads_1)" "$(field "$sid" reads_2)" \
    > "$OUT/logs/flucut/$sid.log" 2>&1 || {
    fail flucut "$sid" "flucut failed (see logs/flucut/$sid.log)"
    return 0; }
  mv "$out.log" "$out/flucut.log"
  echo "trimmed: $sid"
}

step_flucut() { each flucut_one; }

step_score() {
  if ! has_resource truth_genomes; then
    echo "the dataset gives no truth: nothing scored"
    return
  fi
  "$PYTHON" score_arms.py "$(dataset_get resources.truth_genomes)" "$JOBS"
}

step_compare() {
  "$PYTHON" compare_arms.py "$JOBS"
  if has_resource labels; then
    "$PYTHON" compare_labels.py "$(dataset_get resources.labels)"
  fi
}

step_summary() {
  [ ! -s "$OUT/results/tables/scores.tsv" ] || "$PYTHON" tables.py
  "$PYTHON" summary.py
}

export -f die has_resource dataset_get dataset_tool settings_get field fail \
  flucut_done after_reads irma_one before_one after_one flucut_one samples
study_main "$@"
