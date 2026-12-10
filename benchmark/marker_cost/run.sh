#!/bin/bash
# Time flucut with and without the marker reading, and with the marker
# search skipped for reads that are discarded or not placed, on one
# machine, one input at a time.
#
# Usage: ./run.sh <results dir>
#
# Environment:
#   BUILDS   name=path of each flucut binary, e.g. "base=/p/a new=/p/b"
#   SETS     name=platform=input[,input2] of each data set
#   CONFIGS  name=build=options of each timed configuration (the build is
#            a name of BUILDS; the platform of the set is added; "-" for
#            no options); a configuration is run on the sets listed in
#            ONLY_<name> (default: all)
#   ROUNDS   rounds (default 5); each round runs every configuration on
#            every set, in an order turned by one place per round
#   THREADS  flucut -j and processors used (default 4)
#   WORK     directory for inputs and outputs (default /dev/shm/marker_cost)
#
# The processors are the quietest ones of one NUMA node, the commands are
# confined to them (taskset), and each round waits until they are quiet.
# Output: <results dir>/times.tsv (every run), inputs.tsv (reads and bases of
# each set), medians.tsv (the median wall seconds of each configuration on
# each set, with the size of the input), machine.txt.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
quiet=$here/../trimmers/scripts/quiet_cpus.py
res=$1; mkdir -p "$res"
ROUNDS=${ROUNDS:-5}; THREADS=${THREADS:-4}; WORK=${WORK:-/dev/shm/marker_cost}
mkdir -p "$WORK/in"
cpus=$(python3 -I "$quiet" choose "$THREADS" 30); cpus=${cpus%%$'\t'*}
{ date -u +%FT%TZ; lscpu | grep 'Model name'; echo "processors $cpus";
  echo "load at start $(cut -d' ' -f1-3 /proc/loadavg)"; } > "$res/machine.txt"
declare -A build set_platform set_inputs conf_build conf_opts
for b in $BUILDS; do build[${b%%=*}]=${b#*=}; done
sets=(); for s in $SETS; do
  n=${s%%=*}; rest=${s#*=}; set_platform[$n]=${rest%%=*}; inputs=""
  for f in $(tr , ' ' <<<"${rest#*=}"); do
    dest=$WORK/in/$n.$(basename "$f")
    cp "$f" "$dest"; inputs+=" $dest"
  done
  set_inputs[$n]=$inputs; sets+=("$n"); done
confs=(); for c in $CONFIGS; do
  n=${c%%=*}; rest=${c#*=}; conf_build[$n]=${rest%%=*}; conf_opts[$n]=${rest#*=}
  confs+=("$n"); done
printf 'round\tset\tconfig\twall_s\tcpu_s\tload\n' > "$res/times.tsv"
run() { # set config
  local s=$1 c=$2 o=${conf_opts[$c]//,/ }; [ "$o" = - ] && o=""
  local out=$WORK/out; rm -rf "$out"
  /usr/bin/time -f "%e\t%U\t%S" -o "$WORK/t" taskset -c "$cpus" \
    "${build[${conf_build[$c]}]}" -q -j "$THREADS" -p "${set_platform[$s]}" $o \
    -o "$out" ${set_inputs[$s]} > /dev/null
  awk -v r="$3" -v s="$s" -v c="$c" -v l="$(cut -d' ' -f1 /proc/loadavg)" \
    '{printf "%s\t%s\t%s\t%s\t%.2f\t%s\n", r, s, c, $1, $2+$3, l}' "$WORK/t" \
    >> "$res/times.tsv"
}
for s in "${sets[@]}"; do for c in "${confs[@]}"; do  # warm-up, not recorded
  only=ONLY_$c; [[ -n ${!only:-} && " ${!only} " != *" $s "* ]] && continue
  run "$s" "$c" 0; sed -i '$d' "$res/times.tsv"; done; done
for r in $(seq 1 "$ROUNDS"); do
  python3 -I "$quiet" wait "$cpus" 0.05 900 > /dev/null || true
  for s in "${sets[@]}"; do
    n=${#confs[@]}
    for i in $(seq 0 $((n - 1))); do
      c=${confs[$(( (i + r) % n ))]}
      only=ONLY_$c; [[ -n ${!only:-} && " ${!only} " != *" $s "* ]] && continue
      run "$s" "$c" "$r"
    done
  done
done
# the size of each input: reads (pairs for paired data) and bases
printf 'set\treads\tbases\n' > "$res/inputs.tsv"
for s in "${sets[@]}"; do
  first=${set_inputs[$s]%% *}
  reads=$(zcat -f "$first" | awk 'END { print NR / 4 }')
  bases=$(zcat -f ${set_inputs[$s]} |
          awk 'NR % 4 == 2 { n += length($0) } END { print n }')
  printf '%s\t%s\t%s\n' "$s" "$reads" "$bases" >> "$res/inputs.tsv"
done
python3 -I - "$res" <<'PY'
import csv, statistics, sys
res = sys.argv[1]
size = {r["set"]: r
        for r in csv.DictReader(open(res + "/inputs.tsv"), delimiter="\t")}
walls = {}
for r in csv.DictReader(open(res + "/times.tsv"), delimiter="\t"):
  walls.setdefault((r["set"], r["config"]), []).append(float(r["wall_s"]))
with open(res + "/medians.tsv", "w") as out:
  out.write("set\tconfig\trounds\treads\tmegabases\tmedian_wall_s\t"
            "megabases_per_s\n")
  for (s, c), w in sorted(walls.items()):
    m = statistics.median(w)
    mb = int(size[s]["bases"]) / 1e6
    out.write("%s\t%s\t%d\t%s\t%.1f\t%.2f\t%.1f\n"
              % (s, c, len(w), size[s]["reads"].split(".")[0], mb, m, mb / m))
PY
rm -rf "$WORK"
