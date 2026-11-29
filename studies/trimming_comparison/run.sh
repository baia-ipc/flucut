#!/bin/bash
# Trimming comparison: two or more ways of running flucut (arms: a
# program and its options) on the same reads, compared read by read, and
# scored against the truth where the reads are simulated (see README.md).
#
# Usage:
#   run.sh --settings <settings.yaml> <dataset.yaml> <output-dir> [step ...]
#
#   trim     trim every sample with every arm (work/trim/<arm>/<sample>/);
#            results/arms.tsv: each arm's program, its checksum, options
#   compare  each arm against the first, read by read:
#            results/<first>_vs_<arm>/files.tsv (per input file),
#            by_group.tsv (summed by the group column of the settings),
#            reads/<file>.tsv (the reads which differ)
#   score    datasets with a truth only: results/scores.tsv, each arm on
#            each sample scored by read-simulation score-reads, and
#            results/kept_by_kind.tsv, the primer bases which are not
#            the template, in the reads and kept, by kind of read
#   summary  with summary in the settings: results/summary.tsv (one row
#            per sample and arm) and summary_by_condition.tsv (over the
#            replicates)
#   manuscript  with table in the settings: the summary by condition as
#            a LaTeX table (results/manuscript/summary_by_condition.tex)
#
# The dataset gives sample, reads_1 and optionally reads_2, platform,
# flucut_options (added to every arm's options for that sample), truth
# (the directory of read-simulation simulate) and the group column.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim compare score summary manuscript)

study_requirements() {
  [ -n "$SETTINGS" ] || die "give the arms with --settings (see settings/)"
  require_flucut
  dataset_require sample,reads_1
  [ "$(settings_list arms name | wc -l)" -ge 2 ] ||
    die "the settings give fewer than two arms"
  # references_from: truth, or an arm listed before this one
  settings_list arms name,references_from | awk -F'\t' '
    $1 == "untrimmed" { print "an arm cannot be named untrimmed"; exit 1 }
    $2 != "" && $2 != "truth" && !($2 in seen) {
      print "arm " $1 ": no arm " $2 " before it"; exit 1 }
    { seen[$1] = 1 }' >&2 || die "the arms of the settings are not usable"
}

# work/samples.tsv: sample reads_1 reads_2 platform flucut_options truth
# group, "-" for an empty value (bash's read would merge empty fields)
write_samples() {
  local group
  group=$(settings_get group_by "")
  dataset_samples sample,reads_1 \
    "reads_2,platform,flucut_options,truth${group:+,$group}" |
    awk -F'\t' -v OFS='\t' '{ NF = 7; for (i = 1; i <= 7; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
}

# work/arms.tsv: arm program options references_from ("-" for none); a
# program given by a relative path is relative to the settings file
write_arms() {
  settings_list arms name,flucut,options,references_from |
    awk -F'\t' -v OFS='\t' -v f="$FLUCUT" -v d="$(dirname "$SETTINGS")" '{
      NF = 4
      if ($2 == "") $2 = f; else if ($2 !~ /^\//) $2 = d "/" $2
      if ($3 == "") $3 = "-"
      if ($4 == "") $4 = "-"
      print }' > "$OUT/work/arms.tsv"
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

# the name of the reads flucut writes for an input file
trimmed_name() {
  basename "$1" | sed -E 's/\.(fastq|fq)(\.gz)?$//'
}

# the references of an arm for a sample (empty: flucut's choice):
# references <references_from> <sample> <truth>
references() {
  case $1 in
    -) ;;
    truth) [ "$3" != - ] || { echo "$2: no truth" >&2; return 1; }
           echo "$3/genome.fasta" ;;
    *) "$PYTHON" "$STUDY_DIR/scripts/references_used.py" \
         "$OUT/work/trim/$1/$2" ;;
  esac
}

trim_one() {
  local arm=$1 sample=$2 program options from reads_1 reads_2 extra truth
  IFS=$'\t' read -r _ program options from < <(awk -F'\t' -v a="$arm" \
    '$1 == a' "$OUT/work/arms.tsv")
  IFS=$'\t' read -r _ reads_1 reads_2 _ extra truth _ < <(awk -F'\t' \
    -v s="$sample" '$1 == s' "$OUT/work/samples.tsv")
  options=$(nodash "$options")
  extra=$(nodash "$extra")
  reads_2=$(nodash "$reads_2")
  local refs
  refs=$(references "$from" "$sample" "$truth")
  local out=$OUT/work/trim/$arm/$sample
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$program" -q -j "$THREADS" -o "$out" -L "$out.log" $options \
    ${refs:+-r "$refs"} $extra "$reads_1" ${reads_2:+"$reads_2"}
}
export -f trim_one nodash references

step_trim() {
  write_samples
  write_arms
  {
    echo -e "arm\tflucut\tflucut_sha256\toptions\treferences_from"
    while IFS=$'\t' read -r arm program options from; do
      sha=$(sha256sum < "$program" | cut -d' ' -f1)
      echo -e "$arm\t$program\t$sha\t$(nodash "$options")\t$(nodash \
        "$from")"
    done < "$OUT/work/arms.tsv"
  } > "$OUT/results/arms.tsv"
  # arm after arm (an arm may take the references of one before it), the
  # samples of an arm at once
  local arm
  for arm in $(cut -f1 "$OUT/work/arms.tsv"); do
    cut -f1 "$OUT/work/samples.tsv" | sed "s/^/$arm /" |
      xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _
  done
}

# the comparison of one input file: <a> <b> <sample> <file> <label>;
# writes files/<label>.tsv (header and row, with the group in front)
compare_one() {
  local a=$1 b=$2 sample=$3 file=$4 label=$5 platform truth group
  IFS=$'\t' read -r _ _ _ platform _ truth group < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  truth=$(nodash "$truth")
  local region=$END_REGION_DEFAULT name
  [ "$platform" = illumina ] && region=$END_REGION_ILLUMINA
  name=$(trimmed_name "$file")
  local dir=$OUT/results/${a}_vs_$b
  "$PYTHON" "$STUDY_DIR/scripts/compare_trimmed.py" "$file" \
    "$OUT/work/trim/$a/$sample/$name.fastq.gz" \
    "$OUT/work/trim/$b/$sample/$name.fastq.gz" "$label" \
    --end-region "$region" --virus "$VIRUS" \
    ${truth:+--truth "$truth/truth.tsv.gz"} \
    --reads-out "$dir/reads/$label.tsv" |
    awk -v g="$group" 'NR == 1 { print "group\t" $0; next }
                       { print g "\t" $0 }' > "$dir/files/$label.tsv"
}
export -f compare_one trimmed_name

step_compare() {
  local a b dir
  export END_REGION_DEFAULT END_REGION_ILLUMINA VIRUS
  END_REGION_DEFAULT=$(settings_get end_region.default 160)
  END_REGION_ILLUMINA=$(settings_get end_region.illumina 60)
  VIRUS=$(dataset_get virus)
  a=$(head -n 1 "$OUT/work/arms.tsv" | cut -f1)
  for b in $(tail -n +2 "$OUT/work/arms.tsv" | cut -f1); do
    dir=$OUT/results/${a}_vs_$b
    rm -rf "$dir"
    mkdir -p "$dir/reads" "$dir/files"
    # one job per input file, labelled <sample>, or <sample>_1 and _2
    while IFS=$'\t' read -r sample reads_1 reads_2 _; do
      if [ "$reads_2" != - ]; then
        echo "$a $b $sample $reads_1 ${sample}_1"
        echo "$a $b $sample $reads_2 ${sample}_2"
      else
        echo "$a $b $sample $reads_1 $sample"
      fi
    done < "$OUT/work/samples.tsv" |
      xargs -P "$((JOBS * 2))" -L 1 bash -c 'compare_one "$@"' _
    local files=("$dir"/files/*.tsv)
    {
      head -n 1 "${files[0]}"
      for f in "${files[@]}"; do tail -n +2 "$f"; done
    } | sorted_table "$dir/files.tsv"
    rm -r "$dir/files"
    "$PYTHON" "$STUDY_DIR/scripts/sum_by_group.py" "$dir/files.tsv" \
      > "$dir/by_group.tsv"
  done
}

# the scores of one arm (or the untrimmed reads) on one sample:
# work/score/<sample>.<arm>.tsv and .kinds.tsv (no header)
score_one() {
  local arm=$1 sample=$2 reads_1 truth reads
  IFS=$'\t' read -r _ reads_1 _ _ _ truth _ < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  reads=$reads_1
  [ "$arm" = untrimmed ] ||
    reads=$OUT/work/trim/$arm/$sample/$(trimmed_name "$reads_1").fastq.gz
  local out=$OUT/work/score/$sample.$arm
  "$PYTHON" "$REPO/eval-tools/read-simulation/read-simulation" \
    score-reads "$truth" "$reads" "$sample:$arm" --no-header > "$out.tsv"
  [ "$arm" = untrimmed ] ||
    "$PYTHON" "$STUDY_DIR/scripts/kept_by_kind.py" "$truth" "$reads" \
      "$sample" "$arm" --no-header > "$out.kinds.tsv"
}
export -f score_one

step_score() {
  if ! cut -f6 "$OUT/work/samples.tsv" | grep -qvx -- -; then
    echo "no truth in the dataset: nothing to score" >&2
    return
  fi
  local arms arm
  export REPO
  arms=$(cut -f1 "$OUT/work/arms.tsv")
  [ "$(settings_get untrimmed false)" != true ] ||
    arms="untrimmed $arms"
  rm -rf "$OUT/work/score"
  mkdir -p "$OUT/work/score"
  for arm in $arms; do
    awk -F'\t' -v a="$arm" '$6 != "-" { print a, $1 }' \
      "$OUT/work/samples.tsv"
  done | xargs -P "$JOBS" -L 1 bash -c 'score_one "$@"' _
  {
    echo -e "label\t$("$PYTHON" \
      "$REPO/eval-tools/read-simulation/read-simulation" \
      score-reads --columns)"
    find "$OUT/work/score" -name '*.tsv' ! -name '*.kinds.tsv' -exec cat {} +
  } | sorted_table "$OUT/results/scores.tsv"
  {
    "$PYTHON" "$STUDY_DIR/scripts/kept_by_kind.py" --columns
    find "$OUT/work/score" -name '*.kinds.tsv' -exec cat {} +
  } | sorted_table "$OUT/results/kept_by_kind.tsv"
}

step_summary() {
  if ! settings_get summary "" | grep -q .; then
    echo "no summary in the settings" >&2
    return
  fi
  [ -s "$OUT/results/scores.tsv" ] || die "no scores: run the step score"
  "$PYTHON" "$STUDY_DIR/scripts/summarise_scores.py" "$OUT/results" \
    "$DATASET" "$SETTINGS"
}

step_manuscript() {
  if ! settings_get table "" | grep -q .; then
    echo "no table in the settings" >&2
    return
  fi
  [ -s "$OUT/results/summary_by_condition.tsv" ] ||
    die "no summary by condition: run the step summary"
  mkdir -p "$OUT/results/manuscript"
  "$PYTHON" "$STUDY_DIR/scripts/summary_table.py" "$OUT/results" \
    "$DATASET" "$SETTINGS" > "$OUT/results/manuscript/summary_by_condition.tex"
}

study_main "$@"
