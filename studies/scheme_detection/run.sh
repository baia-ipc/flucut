#!/bin/bash
# Scheme detection: the primer scheme flucut chooses from the reads
# (-s auto) in each sample, against the scheme of the sample's protocol
# (see README.md).
#
# Usage: run.sh <dataset.yaml> <output-dir> [step ...]
#
#   run      flucut -s auto on every sample; only its summary and log
#            are kept (work/flucut/<sample>/)
#   choice   results/choice.tsv: the scheme chosen in each sample, the
#            counts it was chosen on, and whether it is the one expected;
#            results/choice_by_protocol.tsv: the same summed by protocol
#   timing   (not run by default; alone, on a quiet machine) the files of
#            settings.yaml (timing.files): results/timing_choice.tsv, the
#            processor time of the choice (flucut -D) on their first
#            reads; results/timing_runs.tsv, whole runs with -s auto and
#            with the scheme it chose given; results/timing_machine.tsv
#
# The dataset gives sample, reads_1, primer_scheme (the scheme expected,
# "untailed", "none" or "-") and optionally reads_2, platform, protocol and
# flucut_options (added to -s auto for that sample).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(run choice timing)
DEFAULT_STEPS=(run choice)

study_requirements() {
  require_flucut
  dataset_require sample,reads_1,primer_scheme
}

nodash() { [ "$1" = - ] || printf '%s' "$1"; }

run_one() {
  local sample=$1 reads_1 reads_2 extra
  IFS=$'\t' read -r _ reads_1 reads_2 extra < <(awk -F'\t' -v s="$sample" \
    '$1 == s' "$OUT/work/samples.tsv")
  reads_2=$(nodash "$reads_2")
  extra=$(nodash "$extra")
  local out=$OUT/work/flucut/$sample
  rm -rf "$out"
  mkdir -p "$out"
  # shellcheck disable=SC2086
  "$FLUCUT" -q -j "$THREADS" -o "$out" -L "$out.log" -s auto $extra \
    "$reads_1" ${reads_2:+"$reads_2"}
  # the choice is in the summary: the trimmed reads are not needed
  find "$out" -name '*.fastq.gz' -delete
}
export -f run_one nodash

step_run() {
  dataset_samples sample,reads_1 reads_2,flucut_options |
    awk -F'\t' -v OFS='\t' '{ NF = 4; for (i = 1; i <= 4; i++)
                               if ($i == "") $i = "-"; print }' \
    > "$OUT/work/samples.tsv"
  cut -f1 "$OUT/work/samples.tsv" |
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _
}

step_choice() {
  dataset_samples sample,primer_scheme platform,protocol |
    awk -F'\t' -v OFS='\t' '{ print $1, ($3 == "" ? "-" : $3),
                              ($4 == "" ? "-" : $4), $2 }' \
    > "$OUT/work/expected.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/choice_table.py" "$OUT/work/expected.tsv" \
    "$OUT/work/flucut" > "$OUT/results/choice.tsv"
  "$PYTHON" "$STUDY_DIR/scripts/choice_summary.py" \
    "$OUT/results/choice.tsv" > "$OUT/results/choice_by_protocol.tsv"
}

# one timed run of flucut, a row of processor and wall seconds:
# timed <output> <flucut arguments...>
timed() {
  local out=$1
  shift
  rm -rf "$out"
  /usr/bin/time -f '%U %S %e' -o "$out.time" "$FLUCUT" -q -o "$out" "$@" \
    > /dev/null 2>&1
  awk '{ printf "%.2f\t%.2f\n", $1 + $2, $3 }' "$out.time"
}

step_timing() {
  local dir=$OUT/work/timing entry label rest source path reads first
  local n reps scheme rep order s
  local join=$REPO/eval-tools/sample-runner/sample_runner/join_reads.sh
  mkdir -p "$dir"
  n=$(settings_get timing.choice_reads)
  {
    date -u +%FT%TZ
    hostname
    lscpu | grep 'Model name'
    echo "load at start $(cut -d' ' -f1-3 /proc/loadavg)"
    echo "flucut $FLUCUT $(md5sum < "$FLUCUT" | cut -d' ' -f1)"
  } > "$OUT/results/timing_machine.tsv"
  printf 'file\trepetition\tprocessor_seconds\n' \
    > "$OUT/results/timing_choice.tsv"
  printf 'file\treads\tscheme\trepetition\tprocessor_seconds\twall_seconds\n' \
    > "$OUT/results/timing_runs.tsv"
  for entry in $(settings_get timing.files); do
    label=${entry%%=*} rest=${entry#*=}
    source=${rest%%=*} path=${rest#*=}
    reads=$dir/$label.fastq.gz
    if [ ! -s "$reads" ]; then
      if [ "$source" = file ]; then cp "$path" "$reads"
      else bash "$join" "$source" "$path" "$reads" > /dev/null; fi
    fi
    first=$dir/$label.first.fastq
    gzip -dc "$reads" | head -n $((4 * n)) > "$first" || true
    for rep in $(seq 1 "$(settings_get timing.choice_repetitions)"); do
      rm -rf "$dir/choice"
      "$FLUCUT" -D -j 1 -r off -s auto -o "$dir/choice" "$first" 2>&1 |
        sed -n 's/.*Primer scheme chosen in \([0-9.]*\) s of processor'\
' time.*/\1/p' |
        awk -v f="$label" -v r="$rep" '{ print f "\t" r "\t" $1 }' \
        >> "$OUT/results/timing_choice.tsv"
    done
    scheme=$("$PYTHON" -c 'import json, sys
print(json.load(open(sys.argv[1]))["scheme"]["name"])' \
      "$dir/choice/flucut_summary.json")
    rm -f "$first"
    local count
    count=$(gzip -dc "$reads" | awk 'END { print NR / 4 }')
    reps=$(settings_get timing.run_repetitions)
    for rep in $(seq 1 "$reps"); do
      # the order of the pair alternates
      order="auto $scheme"
      [ $((rep % 2)) -eq 0 ] && order="$scheme auto"
      for s in $order; do
        printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$count" "$s" "$rep" \
          "$(timed "$dir/run" -j "$(settings_get timing.run_threads)" \
             -s "$s" "$reads")" >> "$OUT/results/timing_runs.tsv"
      done
    done
    rm -rf "$dir/run" "$dir/run.time" "$dir/choice"
  done
  echo "load at end $(cut -d' ' -f1-3 /proc/loadavg)" \
    >> "$OUT/results/timing_machine.tsv"
}

study_main "$@"
