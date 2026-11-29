#!/bin/bash
# Time and memory of every configuration (run.sh timings; the variables
# and functions of run.sh and scripts/jobs.sh are in the environment).
#
# For each set of TIMING_SETS, the reads of seed 1 repeated
# TIMING_COPIES times (the read names made unique) are trimmed by every
# configuration run on its kind of reads except "untrimmed", with the parameters
# of the tuning, on TIMING_THREADS threads where the tool has an option
# for it. The inputs and outputs are in TIMING_DIR (a memory file
# system, so that no network disk is measured).
#
# The machine is shared, so each measurement says how quiet it was:
# - the processors are the TIMING_THREADS quietest of one NUMA node,
#   chosen over 30 seconds (scripts/quiet_cpus.py), and every command is
#   confined to them (MEASURE_CPUS);
# - before each round the script waits, up to QUIET_WAIT seconds, until
#   each of them is busy at most QUIET_BUSY of the time;
# - measure.py records the load average and the CPU time other programs
#   spent on these processors during the command. A measurement in which
#   other programs used more than OTHER_MAX of a processor on average is
#   marked disturbed and repeated (at most RETRIES times).
# Each configuration is first run once without being recorded; then
# TIMING_REPS rounds, each over all the configurations of all the sets,
# in an order turned by one place in every round.
#
# Output, in results/timings/: machine.tsv (the machine, the processors, the
# load), measurements.tsv (every measurement, disturbed or not, with its
# round and attempt), scripts/<set>/<config>.sh (the commands timed).

set -euo pipefail
QUIET_BUSY=${QUIET_BUSY:-0.05}
QUIET_WAIT=${QUIET_WAIT:-1800}
OTHER_MAX=${OTHER_MAX:-0.05}
RETRIES=${RETRIES:-3}
out=$OUT/results/timings
rm -rf "$out" "$TIMING_DIR"
mkdir -p "$out/scripts" "$TIMING_DIR/sets"

cpus=$("$PYTHON" -I "$SCRIPTS/quiet_cpus.py" choose "$TIMING_THREADS" 30)
export MEASURE_CPUS=${cpus%%$'\t'*}

# the machine
{
  printf 'item\tvalue\n'
  printf 'date\t%s\n' "$(date -u +%FT%TZ)"
  printf 'model\t%s\n' "$(lscpu | sed -n 's/^Model name: *//p')"
  printf 'sockets\t%s\n' "$(lscpu | sed -n 's/^Socket(s): *//p')"
  printf 'processors\t%s\n' "$(nproc --all)"
  printf 'memory\t%s\n' "$(free -g | awk '/^Mem:/ { print $2 " GB" }')"
  printf 'kernel\t%s\n' "$(uname -r)"
  printf 'processors_used\t%s\n' "$MEASURE_CPUS"
  printf 'busy_share_when_chosen\t%s\n' "${cpus#*$'\t'}"
  printf 'threads\t%s\n' "$TIMING_THREADS"
  printf 'load_at_start\t%s\n' "$(cut -d' ' -f1-3 /proc/loadavg)"
  printf 'files\t%s (%s)\n' "$TIMING_DIR" \
    "$(df --output=fstype "$TIMING_DIR" | tail -1)"
  printf 'reads\tseed 1 of %s, %s times\n' "$TIMING_SETS" "$TIMING_COPIES"
} > "$out/machine.tsv"

# the reads, and the scripts of each configuration
for set in $TIMING_SETS; do
  sim=$W/sim/$set/seed1 dir=$TIMING_DIR/sets/$set
  mkdir -p "$dir" "$out/scripts/$set"
  for (( i = 0; i < TIMING_COPIES; i++ )); do
    gzip -dc "$sim/reads.fastq.gz" |
      awk -v c=$i 'NR % 4 == 1 { sub(/^@/, "@c" c "_") } 1'
  done | gzip > "$dir/reads.fastq.gz"
  cp "$sim/genome.fasta" "$dir/"
  [ -e "$sim/barcodes.fasta" ] && cp "$sim/barcodes.fasta" "$dir/"
  kind=$(kind_of "$set")
  for config in $("$PYTHON" -I "$SCRIPTS/configs.py" list "$CONFIGS" \
                   "$kind"); do
    [ "$config" = untrimmed ] && continue
    fp=$(config_params "$config" "$kind")
    write_script "$out/scripts/$set/$config.sh" \
      "$TIMING_DIR/out/$set/$config" "$dir" "${fp%%$'\t'*}" \
      "${fp#*$'\t'}" "$TIMING_THREADS"
    echo "$set $config"
  done
done > "$TIMING_DIR/list"

measure() {  # <round> <attempt> <set> <config>
  "$PYTHON" -I "$BENCH/scoring/measure.py" "$1"$'\t'"$2"$'\t'"$3"$'\t'"$4" \
    "bash $out/scripts/$3/$4.sh > /dev/null 2>&1" < /dev/null
}

# one run of each, not recorded
while read -r set config; do
  measure 0 0 "$set" "$config" > /dev/null
done < "$TIMING_DIR/list"

printf '%s\t' round attempt set config wall_s cpu_s peak_mb load1 \
  other_cpu_s disturbed | sed 's/$/waited_s\n/' > "$out/measurements.tsv"
n=$(wc -l < "$TIMING_DIR/list")
for (( round = 1; round <= TIMING_REPS; round++ )); do
  waited=$("$PYTHON" -I "$SCRIPTS/quiet_cpus.py" wait "$MEASURE_CPUS" \
           "$QUIET_BUSY" "$QUIET_WAIT" | cut -f1) || true
  # the list turned by <round - 1> places
  { tail -n +"$round" "$TIMING_DIR/list"
    head -n "$((round - 1))" "$TIMING_DIR/list"; } |
  while read -r set config; do
    for (( attempt = 1; attempt <= RETRIES; attempt++ )); do
      line=$(measure "$round" "$attempt" "$set" "$config")
      disturbed=$(echo "$line" | awk -F'\t' -v max="$OTHER_MAX" \
        -v n="${MEASURE_CPUS//[^,]/}" \
        '{ print ($9 > max * $5 * (length(n) + 1)) ? "yes" : "no" }')
      printf '%s\t%s\t%s\n' "$line" "$disturbed" "${waited:-NA}" \
        >> "$out/measurements.tsv"
      [ "$disturbed" = no ] && break
      waited=$("$PYTHON" -I "$SCRIPTS/quiet_cpus.py" wait "$MEASURE_CPUS" \
               "$QUIET_BUSY" "$QUIET_WAIT" | cut -f1) || true
    done
  done
  echo "round $round of $TIMING_REPS done ($n configurations)"
done
printf 'load_at_end\t%s\n' "$(cut -d' ' -f1-3 /proc/loadavg)" \
  >> "$out/machine.tsv"
rm -rf "$TIMING_DIR"
