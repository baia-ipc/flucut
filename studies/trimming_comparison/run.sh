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
#            each sample scored by benchmark/scoring/score_reads.py
#
# The dataset gives sample, reads_1 and optionally reads_2, platform,
# flucut_options (added to every arm's options for that sample), truth
# (the directory of benchmark/simulation/simulate.py) and the group column.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(trim compare score)

study_requirements() {
  [ -n "$SETTINGS" ] || die "give the arms with --settings (see settings/)"
  require_flucut
  dataset_require sample,reads_1
  [ "$(settings_list arms name | wc -l)" -ge 2 ] ||
    die "the settings give fewer than two arms"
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

# work/arms.tsv: arm program options ("-" for none)
write_arms() {
  settings_list arms name,flucut,options |
    awk -F'\t' -v OFS='\t' -v f="$FLUCUT" '{ NF = 3; if ($2 == "") $2 = f
                                             if ($3 == "") $3 = "-"; print }' \
    > "$OUT/work/arms.tsv"
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

# the name of the reads flucut writes for an input file
trimmed_name() {
  basename "$1" | sed -E 's/\.(fastq|fq)(\.gz)?$//'
}

trim_one() {
  local arm=$1 sample=$2 program options reads_1 reads_2 extra
  IFS=$'\t' read -r _ program options < <(awk -F'\t' -v a="$arm" '$1 == a' \
    "$OUT/work/arms.tsv")
  IFS=$'\t' read -r _ reads_1 reads_2 _ extra _ < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  options=$(nodash "$options")
  extra=$(nodash "$extra")
  reads_2=$(nodash "$reads_2")
  local out=$OUT/work/trim/$arm/$sample
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$program" -q -j "$THREADS" -o "$out" -L "$out.log" $options $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
}
export -f trim_one nodash

step_trim() {
  write_samples
  write_arms
  {
    echo -e "arm\tflucut\tflucut_sha256\toptions"
    while IFS=$'\t' read -r arm program options; do
      sha=$(sha256sum < "$program" | cut -d' ' -f1)
      echo -e "$arm\t$program\t$sha\t$(nodash "$options")"
    done < "$OUT/work/arms.tsv"
  } > "$OUT/results/arms.tsv"
  cut -f1 "$OUT/work/arms.tsv" | while IFS=$'\t' read -r arm; do
    cut -f1 "$OUT/work/samples.tsv" | sed "s/^/$arm /"
  done | xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _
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

step_score() {
  if ! cut -f6 "$OUT/work/samples.tsv" | grep -qvx -- -; then
    echo "no truth in the dataset: nothing to score" >&2
    return
  fi
  local first=1 arm sample reads_1 truth
  {
    while IFS=$'\t' read -r arm _; do
      while IFS=$'\t' read -r sample reads_1 _ _ _ truth _; do
        [ "$truth" != - ] || continue
        "$PYTHON" "$REPO/benchmark/scoring/score_reads.py" "$truth" \
          "$OUT/work/trim/$arm/$sample/$(trimmed_name "$reads_1").fastq.gz" \
          "$sample:$arm" $([ $first = 1 ] || echo --no-header)
        first=0
      done < "$OUT/work/samples.tsv"
    done < "$OUT/work/arms.tsv"
  } | sorted_table "$OUT/results/scores.tsv"
}

study_main "$@"
