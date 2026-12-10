#!/bin/bash
# Consensus by deletion handling: the IRMA consensus of each sample with
# the reads of internal deletions (deletion reads) handled four ways,
# compared with each other and, on simulated samples, scored against
# the truth (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   trim       flucut on each sample twice: --deletions keep --by-category
#              (arms A, B, D) and --deletions cut (arm C)
#   assemble   IRMA on the reads of each arm (A: all reads; B: the 5' terminal
#              reads; C: the cut reads; D: all reads but the
#              deletion reads)
#   correct    arm E: the consensus of C corrected by read class
#              (irma-before-after correct, classes from the mapping of
#              amplicon-classifier, run here on the raw reads of a sample
#              that gives no classifier_dir)
#   left_out   the reads B leaves out, mapped to the consensus of A, and
#              their bases counted
#   compare    each arm B, C, D against A, column by column
#   tables     the tables over the samples: the arms against A, A against
#              C judged by B and D, the junction signature, reading
#              frames, every pair of arms, arm E judged by B and D
#   full_depth how often a majority of n 5' terminal reads of B is wrong
#   truth      the consensus of every arm scored against the truth (only
#              for a dataset with the resource truth_genomes)
#   figures    the depth along the segments of each sample
#   summary    results/summary.tsv: the measured quantities
#
# The dataset gives, per sample: sample and reads_1; optionally
# flucut_options, classifier_dir (amplicon-classifier's output on the
# raw reads: it gives arm E its read classes and the junctions),
# subtype and chemistry; for simulated samples genome, mixture and
# variant. Where it gives the outputs of an arm made
# elsewhere, they are read and not made again: flucut_classes_dir,
# flucut_deletions_cut_dir, irma_uncut_dir (arm A: IRMA on the trimmed
# reads with the deletion reads left whole, with irma_log_path, its log;
# its reads are those of flucut_classes_dir), irma_full_templates_dir,
# irma_deletions_cut_dir, irma_no_deletion_reads_dir. Resources
# (optional): classifier_reference_panel,
# deletion_junction_table, truth_genomes. Programs: irma.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim assemble correct left_out compare tables full_depth truth
       figures summary)


study_requirements() {
  dataset_require sample,reads_1 "" irma
  require_flucut
}

# the dataset columns of the outputs of the arms: a sample whose
# dataset row gives one of them is not trimmed or assembled for it again
GIVEN=(flucut_classes_dir flucut_deletions_cut_dir irma_uncut_dir
       irma_full_templates_dir irma_deletions_cut_dir
       irma_no_deletion_reads_dir)

# work/samples.tsv: the samples, with the outputs of each arm (the
# dataset's, or those this run makes) and the other inputs of each
study_setup() {
  local optional
  optional=$(IFS=,; echo "${GIVEN[*]}"),irma_log_path
  optional+=,subtype,chemistry,genome,mixture,variant
  optional+=,flucut_options,classifier_dir
  dataset_samples sample,reads_1 "$optional" | awk -F'\t' -v OFS='\t' \
      -v out="$OUT/results/samples" '
    BEGIN { print "sample_id", "reads", "flucut_keep", "flucut_cut",
              "irma_a", "irma_b", "irma_c", "irma_d", "irma_a_log",
              "flucut_a", "junction_classifier", "subtype", "chemistry",
              "genome",
              "mixture", "variant", "flucut_options",
              "classifier" }
    function given(v, d) { return v != "" ? v : d }
    { s = out "/" $1
      print $1, $2, given($3, s "/flucut_keep"), given($4, s "/flucut_cut"),
        given($5, s "/irma_A"), given($6, s "/irma_B"), given($7, s "/irma_C"),
        given($8, s "/irma_D"), ($5 != "" ? $9 : ""), ($5 != "" ? $3 : ""),
        $16, $10, $11, $12,
        $13, $14, $15, given($16, s "/classifier") }' > "$OUT/work/samples.tsv"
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

# a flucut output is finished when its summary says it is no longer
# running
flucut_done() {
  [ -s "$1/flucut_summary.json" ] &&
    grep -q '"running": false' "$1/flucut_summary.json"
}

trim_one() {
  local sid=$1 reads options how out keep
  reads=$(field "$sid" reads)
  options=$(field "$sid" flucut_options)
  keep=$(field "$sid" flucut_keep)
  mkdir -p "$OUT/logs/flucut/$sid"
  for how in keep cut; do
    out=$(field "$sid" "flucut_$how")
    flucut_done "$out" && continue
    [[ $out == "$OUT"/* ]] ||
      { echo "$sid: no flucut output in $out" >&2; return 1; }
    mkdir -p "$(dirname "$out")"
    rm -rf "$out"
    # shellcheck disable=SC2086
    "$FLUCUT" $options -j "$THREADS" --deletions "$how" \
      $([ "$how" = keep ] && echo --by-category) -o "$out" \
      -L "$out.log" "$reads" > "$OUT/logs/flucut/$sid/$how.log" 2>&1 || {
      echo "flucut failed: $sid $how" >&2; return 1; }
    mv "$out.log" "$out/flucut.log"
  done
  # arm A assembled elsewhere: the reads by class made here must be the
  # reads it was assembled from
  local given
  given=$(field "$sid" flucut_a)
  if [ -n "$given" ] && [[ $keep == "$OUT"/* ]]; then
    [ -s "$keep/same_reads_as_arm_a.txt" ] ||
      "$PYTHON" check_trimming.py "$given"/*.fastq.gz "$keep"/*.*.fastq.gz \
        > "$keep/same_reads_as_arm_a.txt"
    grep -q '^same' "$keep/same_reads_as_arm_a.txt" || {
      echo "$sid: the reads by class are not those of arm A" >&2
      return 1; }
  fi
  echo "trimmed: $sid"
}

step_trim() { each trim_one; }

# the reads of an arm of a sample, on the standard output
arm_reads() {
  local sid=$1 arm=$2 keep cls
  keep=$(field "$sid" flucut_keep)
  case $arm in
    B) cat "$keep"/*.terminal_5p.fastq.gz ;;
    C) cat "$(field "$sid" flucut_cut)"/*.fastq.gz ;;
    A|D)
      for cls in "$keep"/*.*.fastq.gz; do
        [ "$arm" = D ] && [[ $cls == *.deletion.fastq.gz ]] && continue
        cat "$cls"
      done ;;
  esac
}

# IRMA on one arm of one sample; a finished run (its folder) is kept
irma_one() {
  local sid=$1 arm=$2 out reads part log irma
  out=$(field "$sid" "irma_${arm,,}")
  [ -d "$out" ] && return 0
  [[ $out == "$OUT"/* ]] ||
    { echo "$sid: no IRMA run of arm $arm in $out" >&2; return 1; }
  irma=$(dataset_tool irma)
  reads=$OUT/work/reads/$sid.$arm.fastq.gz
  part=$OUT/work/irma/$sid/$arm
  log=$OUT/logs/irma/$sid/$arm.log
  mkdir -p "$(dirname "$reads")" "$(dirname "$part")" "$(dirname "$log")" \
    "$IRMA_TMP"
  arm_reads "$sid" "$arm" > "$reads"
  rm -rf "$part"
  printf 'TMP=%s\n' "$IRMA_TMP" > "$OUT/work/irma_config.sh"
  NSLOTS=$THREADS /usr/bin/time -v "$irma" "$(settings_get irma_module)" \
    "$reads" "$part" --external-config "$OUT/work/irma_config.sh" \
    > "$log" 2>&1 || { echo "IRMA failed: $sid $arm (see $log)" >&2
                       return 1; }
  rm -f "$reads"
  mkdir -p "$(dirname "$out")"
  [ "$(settings_get keep_irma_intermediate)" = true ] ||
    rm -rf "$part/intermediate"
  mv "$part" "$out"
  echo "assembled: $sid $arm"
}

# (ARMS: the arms assembled, default all; e.g. "A B D" while arm C is
# being assembled elsewhere, as the dataset's irma_deletions_cut_dir)
assemble_one() {
  local sid=$1 arm
  for arm in ${ARMS:-A B C D}; do
    irma_one "$sid" "$arm" || return 1
  done
}

step_assemble() {
  IRMA_TMP=${IRMA_TMP:-$OUT/work/irma_tmp}
  export IRMA_TMP
  each assemble_one
}

# arm E of one sample: amplicon-classifier on the raw reads (unless the
# dataset gives its output), then irma-before-after correct on arm C
correct_one() {
  # (sample names may hold a /)
  mkdir -p "$OUT/logs/correct/$(dirname "$1")" \
    "$OUT/logs/classifier/$(dirname "$1")"
  local sid=$1 sd classifier tools work out
  sd=$OUT/results/samples/$sid
  out=$sd/irma_E
  [ -s "$out/segments.tsv" ] && return 0
  tools=$REPO/eval-tools
  classifier=$(field "$sid" classifier)
  if [ ! -s "$classifier/classifier_report.html" ]; then
    [[ $classifier == "$OUT"/* ]] ||
      { echo "$sid: no classifier output in $classifier" >&2; return 1; }
    rm -rf "$classifier"
    PATH=$(dirname "$PYTHON"):$PATH "$PYTHON" \
      "$tools/amplicon-classifier/amplicon-classifier" -j "$THREADS" \
      -o "$classifier" -n "$sid" "$(field "$sid" reads)" \
      > "$OUT/logs/classifier/$sid.log" 2>&1 ||
      { echo "amplicon-classifier failed: $sid" >&2; return 1; }
  fi
  work=$sd/correct_work
  rm -rf "$work" "$out"
  "$PYTHON" "$tools/irma-before-after/irma-before-after" correct \
    -c "$classifier" -o "$work" --min-full 30 "$(field "$sid" irma_c)" \
    > "$OUT/logs/correct/$sid.log" 2>&1 ||
    { echo "correct failed: $sid" >&2; return 1; }
  mv "$work"/*_corrected "$out"
  rmdir "$work"
  echo "corrected: $sid"
}

step_correct() { each correct_one; }

# the reads of the classes arm B leaves out (deletion, internal, and all
# others as "other"), mapped to the plain consensus of A
left_out_one() {
  local sid=$1 out keep cls f category
  out=$OUT/results/samples/$sid/left_out_reads
  keep=$(field "$sid" flucut_keep)
  mkdir -p "$out"
  cat "$(field "$sid" irma_a)"/A_*.fasta > "$out/arm_a_consensus.fasta"
  # the names of the categories (with the other spellings of the names
  # in STORED_NAMES), from flucut_names.py
  local terminal deletion internal
  read -r deletion terminal internal < <("$PYTHON" -c '
from predictions_eval.flucut_names import *
def names(c):
    return [c] + [k for k, v in STORED_NAMES.items() if v == c]
print(CT_DELETION, ",".join(names(CT_TERMINAL_5P)),
      ",".join(names(CT_INTERNAL_5P)))')
  terminal=" ${terminal//,/ } "
  internal=" ${internal//,/ } "
  for cls in deletion internal other; do
    for f in "$keep"/*.*.fastq.gz; do
      category=${f%.fastq.gz}
      category=${category##*.}
      if [[ "$terminal" == *" $category "* ]]; then continue
      elif [ "$category" = "$deletion" ]; then
        [ "$cls" = deletion ] && cat "$f"
      elif [[ "$internal" == *" $category "* ]]; then
        [ "$cls" = internal ] && cat "$f"
      else
        [ "$cls" = other ] && cat "$f"
      fi
    done | minimap2 -t "$THREADS" -ax map-ont "$out/arm_a_consensus.fasta" \
             - 2> "$out/$cls.minimap2.log" |
      samtools sort -@ 2 -o "$out/$cls.bam" -
    samtools index "$out/$cls.bam"
  done
  "$PYTHON" count_bases.py "$out/arm_a_consensus.fasta" \
    "$out"/{deletion,internal,other}.bam | gzip -n > "$out/base_counts.tsv.gz"
  echo "left-out reads mapped: $sid"
}

step_left_out() {
  PATH=$(dirname "$PYTHON"):$PATH
  export PATH
  each left_out_one
}

compare_one() {
  local sid=$1 arm
  for arm in b c d; do
    "$PYTHON" compare_sample.py "$arm" "$sid" || return 1
  done
}

step_compare() { each compare_one; }

step_tables() {
  local site=() junctions=()
  if [ -n "$(settings_get site_codon.anchor "")" ]; then
    site=(--site-segment "$(settings_get site_codon.segment)"
          --site-anchor "$(settings_get site_codon.anchor)")
  fi
  "$PYTHON" collect_tables.py "${site[@]}"
  "$PYTHON" judge_a_c.py
  if dataset_get resources.deletion_junction_table > /dev/null 2>&1; then
    junctions=("$(dataset_get resources.deletion_junction_table)"
               "$(dataset_get resources.classifier_reference_panel)")
  fi
  "$PYTHON" junction_signature.py "${junctions[@]}" --jobs "$JOBS"
  "$PYTHON" check_orfs.py --jobs "$JOBS"
  "$PYTHON" compare_pairs.py --jobs "$JOBS"
  "$PYTHON" score_correction.py "$JOBS"
}

step_full_depth() {
  "$PYTHON" full_template_depth.py "$(settings_get full_depth_seed)"
}

step_truth() {
  if ! dataset_get resources.truth_genomes > /dev/null 2>&1; then
    echo "the dataset gives no truth: nothing scored"
    return
  fi
  "$PYTHON" score_truth.py "$(dataset_get resources.truth_genomes)" "$JOBS"
}

step_figures() { "$PYTHON" plot_depth.py; }

step_summary() { "$PYTHON" summary.py; }

export -f die dataset_get dataset_tool settings_get field trim_one \
  flucut_done arm_reads irma_one assemble_one correct_one left_out_one \
  compare_one samples
study_main "$@"
