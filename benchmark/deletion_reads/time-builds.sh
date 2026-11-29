#!/bin/bash
# Time flucut builds against each other on the same reads, as the timings
# of the comparison of trimmers are made: the THREADS quietest processors
# of one NUMA node (QUIET_CPUS: quiet_cpus.py of that comparison), every
# command confined to them (MEASURE_CPUS, benchmark/scoring/measure.py),
# inputs and outputs in a memory file system (WORK), each build first run
# once without being recorded, then ROUNDS rounds over every input and
# build, the builds in an order turned by one place in every round.
#
# Usage: time-builds.sh <outdir> <label>=<flucut> ... -- <label>=<reads> ...
#
# <reads>: a FASTQ file, or a directory of them (joined into one file).
# Output: <outdir>/measurements.tsv (round, input, build, then the
# columns of measure.py: wall s, CPU s, peak MB, load average, CPU s of
# other programs on the processors) and <outdir>/machine.tsv.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-4}
ROUNDS=${ROUNDS:-5}
WORK=${WORK:-/dev/shm/flucut-time-builds-$USER}
QUIET_CPUS=${QUIET_CPUS:?quiet_cpus.py of the comparison of trimmers}
measure="python3 -I $here/../scoring/measure.py"
out=$1; shift
builds=() inputs=()
while [ "$1" != -- ]; do builds+=("$1"); shift; done
shift
inputs=("$@")
mkdir -p "$out"
rm -rf "$WORK"; mkdir -p "$WORK/in"
for x in "${inputs[@]}"; do
  label=${x%%=*} path=${x#*=}
  if [ -d "$path" ]; then
    find "$path" -maxdepth 1 -type f -name '*.fastq*' | sort -V |
      while read -r f; do
        case $f in *.gz) cat "$f" ;; *) gzip -c -1 "$f" ;; esac
      done > "$WORK/in/$label.fastq.gz"
  else
    cp "$path" "$WORK/in/$label.fastq.gz"
  fi
done
cpus=$(python3 -I "$QUIET_CPUS" choose "$THREADS" 30)
export MEASURE_CPUS=${cpus%%$'\t'*}
{
  printf 'item\tvalue\n'
  printf 'date\t%s\n' "$(date -u +%FT%TZ)"
  printf 'model\t%s\n' "$(lscpu | sed -n 's/^Model name: *//p')"
  printf 'processors_used\t%s\n' "$MEASURE_CPUS"
  printf 'busy_share_when_chosen\t%s\n' "${cpus#*$'\t'}"
  printf 'threads\t%s\n' "$THREADS"
  printf 'load_at_start\t%s\n' "$(cut -d' ' -f1-3 /proc/loadavg)"
  for b in "${builds[@]}"; do printf 'build\t%s\n' "$b"; done
  for x in "${inputs[@]}"; do printf 'input\t%s\n' "$x"; done
} > "$out/machine.tsv"
table=$out/measurements.tsv
printf '%s\t' round input build label wall_s cpu_s peak_mb load1 |
  sed 's/$/other_cpu_s/' > "$table"
echo >> "$table"
run() {  # round input build
  local label=${3%%=*} flucut=${3#*=}
  local dir=$WORK/out/$2.$label
  rm -rf "$dir"
  printf '%s\t%s\t%s\t' "$1" "$2" "$label" >> "$table"
  $measure "$2.$label" \
    "$flucut -q -j $THREADS -o $dir $WORK/in/$2.fastq.gz" >> "$table"
}
for x in "${inputs[@]}"; do
  for b in "${builds[@]}"; do run 0 "${x%%=*}" "$b"; done
done
n=${#builds[@]}
for (( r = 1; r <= ROUNDS; r++ )); do
  python3 -I "$QUIET_CPUS" wait "$MEASURE_CPUS" 0.05 1800 > /dev/null || true
  for x in "${inputs[@]}"; do
    for (( k = 0; k < n; k++ )); do
      run "$r" "${x%%=*}" "${builds[$(( (k + r) % n ))]}"
    done
  done
done
rm -rf "$WORK"
