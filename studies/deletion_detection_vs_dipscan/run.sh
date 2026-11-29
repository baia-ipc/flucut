#!/bin/bash
# Deletion detection against DIPScan: flucut and DIPScan on the same
# paired Illumina reads of samples with a simulated internal deletion,
# compared with each other and with the simulated deletions (see
# README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   dipscan     DIPScan on each subset whose samples have no dipscan_dir,
#               all samples of a subset in one Nextflow run
#               (work/dipscan/<subset>/)
#   flucut      flucut --by-category --deletions keep on each sample, with
#               the reference genome DIPScan uses (work/flucut/<sample>/)
#   compare     per sample: the reads described, and what the two tools
#               report compared (results/samples/<sample>/)
#   summary     per subset, the tables over its samples
#               (results/subsets/<subset>/); the subsets of the same
#               genomes side by side (results/depths/)
#   report      figures and the HTML report (results/report/)
#   manuscript  the detection by share of deletion reads as a LaTeX table
#               (results/manuscript/)
#
# The dataset gives, per sample: sample, subset (the samples of a subset
# are one DIPScan run), label (the sample's name in that run), genome,
# subtype, delvg_read_share, reads_1, reads_2, reference_path and,
# optionally, consensus_path, dipscan_dir (DIPScan's output of the
# subset, when it is not to be run) and flucut_options; the resource
# deletions; and the programs dipscan, dipscan_config, nextflow and
# java_home (for the step dipscan).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(dipscan flucut compare summary report manuscript)

study_requirements() {
  require_flucut
  dataset_require sample,subset,label,genome,subtype,delvg_read_share,\
reads_1,reads_2,reference_path deletions
}

scripts() { echo "$STUDY_DIR/scripts"; }

# work/samples.tsv: the samples with the folders of each tool's output
write_samples() {
  local work=$OUT/work
  {
    echo -e "sample\tsubset\tlabel\tgenome\tsubtype\tdelvg_read_share\t\
reads_1\treads_2\treferences\tconsensus\tdipscan_dir\tflucut_dir"
    dataset_samples sample,subset,label,genome,subtype,delvg_read_share,\
reads_1,reads_2,reference_path consensus_path,dipscan_dir |
      awk -F'\t' -v OFS='\t' -v w="$work" '{
        if ($11 == "") $11 = w "/dipscan/" $2
        print $0, w "/flucut/" $1 }'
  } | sorted_table "$work/samples.tsv"
}

# column <name> of work/samples.tsv for sample <sample>
field() {
  awk -F'\t' -v s="$1" -v c="$2" 'NR == 1 { for (i = 1; i <= NF; i++)
    if ($i == c) n = i } NR > 1 && $1 == s { print $n }' \
    "$OUT/work/samples.tsv"
}

samples_of() {  # [<subset>]
  awk -F'\t' -v d="${1:-}" 'NR > 1 && (d == "" || $2 == d) { print $1 }' \
    "$OUT/work/samples.tsv"
}

subsets() { tail -n +2 "$OUT/work/samples.tsv" | cut -f2 | sort -u; }

# results/tools.tsv: the programs of the comparison
write_tools() {
  local dipscan
  dipscan=$(dataset_tool dipscan 2> /dev/null || true)
  {
    echo -e "tool\tversion"
    echo -e "flucut\t$("$FLUCUT" --version 2>&1 | head -n 1), sha256 \
$(sha256sum < "$FLUCUT" | cut -c1-12)"
    if [ -n "$dipscan" ] && [ -d "$dipscan/.git" ]; then
      echo -e "dipscan\tcommit $(git -C "$dipscan" rev-parse --short=7 \
HEAD)"
    fi
  } > "$OUT/results/tools.tsv"
}

run_dipscan() {  # <subset>
  local subset=$1 launch=$OUT/work/dipscan_launch/$1 consensus
  local dipscan nextflow config
  dipscan=$(dataset_tool dipscan)
  nextflow=$(dataset_tool nextflow)
  config=$(dataset_tool dipscan_config)
  export JAVA_HOME
  JAVA_HOME=$(dataset_tool java_home)
  mkdir -p "$launch" "$OUT/logs/dipscan"
  awk -F'\t' -v OFS='\t' -v d="$subset" 'NR > 1 && $2 == d {
    print $3, $7, $8, $9 }' "$OUT/work/samples.tsv" \
    > "$launch/samplesheet.tsv"
  # the consensus correction when the samples name one consensus
  consensus=$(awk -F'\t' -v d="$subset" 'NR > 1 && $2 == d && $10 != "" {
    print $10 }' "$OUT/work/samples.tsv" | sort -u)
  [ "$(printf '%s\n' "$consensus" | wc -l)" -le 1 ] || consensus=
  (
    cd "$launch"
    PATH=$JAVA_HOME/bin:$PATH NXF_HOME=$OUT/work/nextflow_home \
      /usr/bin/time -v "$nextflow" run "$dipscan/main.nf" -c "$config" \
      -profile standard,apptainer -ansi-log false -resume \
      --samplesheet "$launch/samplesheet.tsv" \
      --output "$OUT/work/dipscan/$subset" \
      ${consensus:+--consensus "$consensus"} \
      > "$OUT/logs/dipscan/$subset.log" 2>&1
  )
  cp "$launch/reports/trace.txt" "$OUT/logs/dipscan/${subset}_trace.txt" ||
    true
}

step_dipscan() {
  write_samples
  write_tools
  local subset
  for subset in $(subsets); do
    if awk -F'\t' -v d="$subset" -v w="$OUT/work/dipscan/$subset" \
         'NR > 1 && $2 == d && $11 == w { found = 1 } END { exit !found }' \
         "$OUT/work/samples.tsv"; then
      echo "DIPScan: $subset"
      run_dipscan "$subset"
    else
      echo "DIPScan: $subset, given by the dataset"
    fi
  done
}

flucut_one() {  # <sample>
  local sample=$1 out options
  out=$(field "$sample" flucut_dir)
  options=$(awk -F'\t' -v s="$sample" '$1 == s { print $2 }' \
    "$OUT/work/flucut_options.tsv")
  rm -rf "$out"
  mkdir -p "$out" "$OUT/logs/flucut"
  "$PYTHON" "$(scripts)/label_references.py" \
    "$(field "$sample" references)" > "$out/references.fasta"
  # shellcheck disable=SC2086
  /usr/bin/time -v "$FLUCUT" $options -r "$out/references.fasta" \
    --by-category --deletions keep -j "$THREADS" -v -o "$out" \
    -L "$out/flucut.log" "$(field "$sample" reads_1)" \
    "$(field "$sample" reads_2)" > "$OUT/logs/flucut/$sample.log" 2>&1
}

compare_one() {  # <sample>
  local sample=$1 out=$OUT/results/samples/$1
  mkdir -p "$out" "$OUT/logs/compare"
  {
    "$PYTHON" "$(scripts)/describe_reads.py" "$(field "$sample" reads_1)" \
      "$(field "$sample" reads_2)" > "$out/reads_description.tsv"
    /usr/bin/time -v "$PYTHON" "$(scripts)/compare_sample.py" \
      -d "$DELETIONS" "$OUT/work/samples.tsv" "$sample" "$out"
  } > "$OUT/logs/compare/$sample.log" 2>&1
}
export -f flucut_one compare_one field scripts

step_flucut() {
  [ -f "$OUT/work/samples.tsv" ] || write_samples
  write_tools
  dataset_samples sample flucut_options > "$OUT/work/flucut_options.tsv"
  samples_of | xargs -P "$JOBS" -I{} bash -c 'flucut_one "$@"' _ {} ||
    die "flucut failed on a sample: see $OUT/logs/flucut/"
}

step_compare() {
  export DELETIONS
  DELETIONS=$(dataset_get resources.deletions)
  samples_of | xargs -P "$JOBS" -I{} bash -c 'compare_one "$@"' _ {} ||
    die "a comparison failed: see $OUT/logs/compare/"
}

# the subsets with more than one sample of a genome (the simulations)
simulated_subsets() {
  awk -F'\t' 'NR > 1 { n[$2 "\t" $4]++ } END { for (k in n) if (n[k] > 1) {
    split(k, a, "\t"); print a[1] } }' "$OUT/work/samples.tsv" | sort -u
}

step_summary() {
  local subset deletions tables=()
  deletions=$(dataset_get resources.deletions)
  for subset in $(subsets); do
    "$PYTHON" "$(scripts)/summarise_subset.py" "$OUT/work/samples.tsv" \
      "$subset" "$deletions" "$OUT/results"
  done
  for subset in $(simulated_subsets); do
    tables+=("$OUT/results/subsets/$subset/all_samples.tsv")
  done
  if [ ${#tables[@]} -gt 1 ]; then
    "$PYTHON" "$(scripts)/compare_subsets.py" "$OUT/results/depths" \
      "${tables[@]}"
  fi
}

step_report() {
  local deletions
  deletions=$(dataset_get resources.deletions)
  "$PYTHON" "$(scripts)/plot_depth.py" "$OUT/work/samples.tsv" \
    "$deletions" "$OUT/results"
  "$PYTHON" "$(scripts)/make_report.py" \
    --description "$(dataset_get description)" \
    "$OUT/work/samples.tsv" "$deletions" "$OUT/results"
}

# the simulated subsets, by the median read pairs of their samples
subsets_by_depth() {
  local subset
  for subset in $(simulated_subsets); do
    awk -F'\t' -v s="$subset" 'NR == 1 { for (i = 1; i <= NF; i++)
      if ($i == "read_pairs") c = i; next } { v[++n] = $c }
      END { asort(v); print v[int((n + 1) / 2)] "\t" s }' \
      "$OUT/results/subsets/$subset/all_samples.tsv"
  done | sort -n | cut -f2
}

step_manuscript() {
  local subsets data truth
  mapfile -t subsets < <(subsets_by_depth)
  [ ${#subsets[@]} -ge 2 ] ||
    die "the table needs two simulated subsets of the same genomes"
  data=$(dataset_get caption_data 2> /dev/null || echo "the subsets")
  truth=$(dataset_get caption_truth 2> /dev/null || echo "the dataset")
  mkdir -p "$OUT/results/manuscript"
  "$PYTHON" "$(scripts)/latex_table.py" --data "$data" --truth "$truth" \
    "$OUT/results/subsets" "${subsets[0]}" "${subsets[-1]}" \
    > "$OUT/results/manuscript/detection_by_share.tex"
}

study_main "$@"
