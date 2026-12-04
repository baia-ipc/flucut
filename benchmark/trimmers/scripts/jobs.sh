# The units of work of run.sh (sourced by it): each makes one simulation,
# trimming, scoring or IRMA run, and is run by xargs in parallel. They
# read W (the work directory), SCRIPTS, BENCH, READ_SIMULATION, STUDY_DIR,
# CONFIGS, CHOSEN, PYTHON, THREADS, IRMA_THREADS, TUNING_SEED, ERROR_SET and
# ERROR_SET_RATE from the environment.

# the launchers of the programs of the dataset in <bin>: IRMA at low
# priority, at most $NSLOTS cores (default 4), its working files below
# $IRMA_TMP (default /dev/shm); IRMA-core and dorado as they are.
# write_launchers <bin> <IRMA> <irma-core> <dorado>
write_launchers() {
  local bin=$1
  cat > "$bin/irma" <<EOF
#!/bin/bash
# IRMA as run for the benchmark: low priority, at most \$NSLOTS cores
# (default 4), working files below \$IRMA_TMP (default /dev/shm). A
# configuration given with -c is kept (TMP is set before it).
config=\$(mktemp "\${IRMA_TMP:-/dev/shm}/irma-config-XXXXXX")
printf 'TMP=%s\n' "\${IRMA_TMP:-/dev/shm}" > "\$config"
args=()
while [ \$# -gt 0 ]; do
  case \$1 in
    -c|--external-config) cat "\$2" >> "\$config"; shift 2 ;;
    *) args+=("\$1"); shift ;;
  esac
done
NSLOTS=\${NSLOTS:-4} nice -n 10 '$2' "\${args[@]}" -c "\$config"
status=\$?
rm -f "\$config"
exit \$status
EOF
  chmod +x "$bin/irma"
  ln -sfn "$3" "$bin/irma-core"
  ln -sfn "$4" "$bin/dorado"
}

# simulate_one <outdir> <genome> <seed> [<options of read-simulation simulate>]
simulate_one() {
  local out=$1 genome=$2 seed=$3
  shift 3
  [ -s "$out/truth.tsv.gz" ] && return
  "$PYTHON" -I "$READ_SIMULATION" simulate "$genome" "$out" \
    --seed "$seed" "$@" > "$out.log" 2>&1
}

# the script of one trimming: write_script <script> <outdir> <simdir>
# <family> <params> <threads>; the second line of a script of flucut
# names its build, so that a trimming is made again with another one
# (and only those of flucut)
write_script() {
  local script=$1 out=$2 sim=$3 family=$4 params=$5 threads=$6 barcodes=
  local build=
  [ -e "$sim/barcodes.fasta" ] && barcodes=$sim/barcodes.fasta
  [ "$family" = flucut ] && build="1a # flucut $(cat "$W/bin/flucut.commit")"
  "$PYTHON" -I "$STUDY_DIR/trimmers.py" script "$family" "$out" \
    "$sim/reads.fastq.gz" --genome "$sim/genome.fasta" \
    --barcodes "$barcodes" --threads "$threads" --params "$params" |
    sed "$build" > "$script"
}
# whether two scripts of a trimming run the same commands: same_script
# <a> <b> <family>; for the other tools, a line naming the build of
# flucut (written into their scripts by earlier runs) does not count
same_script() {
  if [ "$3" = flucut ]; then
    cmp -s <(script_text "$1") <(script_text "$2")
  else
    cmp -s <(script_text "$1" | grep -v '^# flucut ') \
      <(script_text "$2" | grep -v '^# flucut ')
  fi
}
# a script with the location of the work folders left out (a run moved
# to another folder runs the same commands): script_text <script>
script_text() {
  sed -E "s#'[^']*/(trim|sim|tuning|errors|coverage|irma_modes)/#'\1/#g" \
    "$1" 2>/dev/null
}

# the family and parameters of a configuration for reads of a kind,
# tab-separated: config_params <config> <kind>
config_params() {
  "$PYTHON" -I "$SCRIPTS/configs.py" params "$CONFIGS" "$CHOSEN" "$1" "$2"
}

# the scores of trimmed reads against the truth, after <prefix> fields:
# score <simdir> <trimmed reads> <prefix>
score() {
  "$PYTHON" -I "$READ_SIMULATION" score-reads "$1" "$2" "$3" --no-header
}

# one parameter set of the tuning: tune_one <kind> <genome> <set>
# <family> <params>; its script, log and score in
# tuning/<set>/<family>/, named after the parameters
tune_one() {
  local kind=$1 genome=$2 set=$3 family=$4
  shift 4
  local params="$*" dir=$W/tuning/$set/$family index
  index=$(echo "$*" | tr ' =' '_-')
  local sim=$W/sim/$set/seed$TUNING_SEED
  [ -s "$dir/$index.score" ] && return
  mkdir -p "$dir"
  write_script "$dir/$index.sh" "$dir/$index" "$sim" "$family" "$params" 1
  bash "$dir/$index.sh" > "$dir/$index.log" 2>&1
  score "$sim" "$dir/$index/trimmed.fastq.gz" x | cut -f2- |
    awk -v p="$kind"$'\t'"$genome"$'\t'"$family"$'\t'"$params" \
      '{ print p "\t" $0 }' \
    > "$dir/$index.score"
  rm -rf "${dir:?}/$index"
}

# one trimming: trim_one <set> <seed> <config>
trim_one() {
  local set=$1 seed=$2 config=$3 dir=$W/trim/$1/seed$2 fp
  fp=$(config_params "$config" "$(kind_of "$set")")
  mkdir -p "$dir"
  write_script "$dir/$config.sh.new" "$dir/$config" "$W/sim/$set/seed$seed" \
    "${fp%%$'\t'*}" "${fp#*$'\t'}" "$THREADS"
  # (done already, with the same commands)
  if same_script "$dir/$config.sh.new" "$dir/$config.sh" "${fp%%$'\t'*}" &&
      [ -s "$dir/$config/trimmed.fastq.gz" ]; then
    rm "$dir/$config.sh.new"
    return
  fi
  mv "$dir/$config.sh.new" "$dir/$config.sh"
  bash "$dir/$config.sh" > "$dir/$config.log" 2>&1 ||
    echo "failed: $dir/$config (see $dir/$config.log)" >&2
}

score_one() {
  local dir=$W/trim/$1/seed$2
  score "$W/sim/$1/seed$2" "$dir/$3/trimmed.fastq.gz" "$1"$'\t'"$2"$'\t'"$3" \
    > "$dir/$3.score"
}

# IRMA (FLU-minion) on trimmed reads, and its amended and majority
# consensus against the truth, after <prefix> fields:
# irma_consensus <trimmed reads> <simdir> <irma dir> <as_is|elongation>
# <prefix>; writes <irma dir>.consensus, unless it is newer than the
# trimmed reads
irma_consensus() {
  local reads=$1 sim=$2 out=$3 mode=$4 prefix=$5 config=()
  [ "$out.consensus" -nt "$reads" ] && return
  [ "$mode" = elongation ] && config=(-c "$STUDY_DIR/envs/irma_elongation.sh")
  rm -rf "$out"
  mkdir -p "$(dirname "$out")"
  NSLOTS=$IRMA_THREADS irma FLU-minion "$reads" "$out" "${config[@]}" \
    > "$out.log" 2>&1 || true
  rm -rf "$out/intermediate" "$out/figures"
  {
    "$PYTHON" -I "$READ_SIMULATION" score-consensus --no-header "$sim" \
      "$out" x | cut -f2- | sed 's/^/amended\t/'
    "$PYTHON" -I "$READ_SIMULATION" score-consensus --plain --no-header \
      "$sim" "$out" x | cut -f2- | sed 's/^/majority\t/'
  } | sed "s/^/$prefix"$'\t'"/" > "$out.consensus"
}

consensus_one() {
  irma_consensus "$W/trim/$1/seed$2/$3/trimmed.fastq.gz" "$W/sim/$1/seed$2" \
    "$W/irma/$1/seed$2/$3" elongation "$1"$'\t'"$2"$'\t'"$3"
}

# flucut with -p nanopore against its default, on seed 1 of a set
platform_one() {
  local set=$1 out=$W/platform_check/$1 same=no
  local default=$W/trim/$set/seed1/flucut/flucut
  rm -rf "$out"
  mkdir -p "$out"
  flucut -q -j "$THREADS" -p nanopore -o "$out" \
    "$W/sim/$set/seed1/reads.fastq.gz"
  cmp -s <(gzip -dc "$out/reads.fastq.gz") \
    <(gzip -dc "$default/reads.fastq.gz") && same=yes
  printf '%s\t1\t%s\t%s\n' "$set" "$("$PYTHON" -c 'import json, sys
print(json.load(open(sys.argv[1]))["settings"]["platform"])' \
    "$default/flucut_summary.json")" "$same"
}

# one configuration on one set of the error series: error_one <rate>
# <seed> <config>; the reads of the error set itself at its own rate
error_one() {
  local rate=$1 seed=$2 config=$3 dir=$W/errors/e$1/seed$2 fp
  local sim=$W/sim/errors/e$rate/seed$seed
  [ "$rate" = "$ERROR_SET_RATE" ] && sim=$W/sim/$ERROR_SET/seed$seed
  fp=$(config_params "$config" "$(kind_of "$ERROR_SET")")
  mkdir -p "$dir"
  write_script "$dir/$config.sh" "$dir/$config" "$sim" "${fp%%$'\t'*}" \
    "${fp#*$'\t'}" "$THREADS"
  bash "$dir/$config.sh" > "$dir/$config.log" 2>&1
  {
    score "$sim" "$dir/$config/trimmed.fastq.gz" \
      "$rate"$'\t'"$seed"$'\t'"$config" |
      tr -d '\n'
    "$PYTHON" -c 'import json, sys
e = json.load(open(sys.argv[1]))["settings"]["max_errors"]
print("\t%s\t%s" % (e["value"], e.get("error_rate", "NA")))' \
      "$dir/$config/flucut/flucut_summary.json"
  } > "$dir/$config.score"
}

# the reads of a configuration for irma_mode_one, trimmed once:
# irma_mode_trim <dir> <set> <config> <simdir>
irma_mode_trim() {
  local dir=$1 set=$2 config=$3 sim=$4 fp
  [ -s "$dir/trim/trimmed.fastq.gz" ] && return
  fp=$(config_params "$config" "$(kind_of "$set")")
  write_script "$dir/trim.sh" "$dir/trim" "$sim" "${fp%%$'\t'*}" \
    "${fp#*$'\t'}" "$THREADS"
  bash "$dir/trim.sh" > "$dir/trim.log" 2>&1
}

# IRMA as it is, or with the elongation, on the reads of a
# configuration: irma_mode_one <set> <seed> <config> <mode>
irma_mode_one() {
  local set=$1 seed=$2 config=$3 mode=$4 dir=$W/irma_modes/$3
  local sim=$W/sim/$set/seed$seed
  mkdir -p "$dir"
  # (the two modes of a configuration share its reads)
  flock "$dir" bash -c 'irma_mode_trim "$@"' _ "$dir" "$set" "$config" \
    "$sim"
  irma_consensus "$dir/trim/trimmed.fastq.gz" "$sim" "$dir/$mode" "$mode" \
    "$set"$'\t'"$seed"$'\t'"$config"$'\t'"$mode"
}

# IRMA as it is on few reads: coverage_one <set> <reads per segment>
# <seed> <config>; the reads simulated like those of <set>
coverage_one() {
  local set=$1 n=$2 seed=$3 config=$4 dir=$W/coverage/n$2/seed$3 fp
  local genome options sim=$W/coverage/n$2/seed$3/sim
  genome=$(read_sets | awk -F'\t' -v s="$set" '$1 == s { print $3 }')
  options=$(read_sets | awk -F'\t' -v s="$set" '$1 == s { print $5 }')
  mkdir -p "$dir"
  # (the configurations of one simulation share it)
  flock "$dir" bash -c 'simulate_one "$@"' _ "$sim" "$genome" "$seed" \
    $options --reads-per-segment "$n"
  fp=$(config_params "$config" "$(kind_of "$set")")
  if [ ! -s "$dir/$config/trimmed.fastq.gz" ]; then
    write_script "$dir/$config.sh" "$dir/$config" "$sim" "${fp%%$'\t'*}" \
      "${fp#*$'\t'}" 1
    bash "$dir/$config.sh" > "$dir/$config.log" 2>&1
  fi
  irma_consensus "$dir/$config/trimmed.fastq.gz" "$sim" "$dir/irma_$config" \
    as_is "$set"$'\t'"$n"$'\t'"$seed"$'\t'"$config"
}

export -f write_launchers simulate_one write_script same_script script_text \
  config_params score \
  tune_one trim_one score_one irma_consensus consensus_one platform_one \
  error_one irma_mode_trim irma_mode_one coverage_one
