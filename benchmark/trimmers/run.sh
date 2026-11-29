#!/bin/bash
# flucut and the other primer trimmers on simulated reads whose origin is
# known for every base: each comparator tuned on reads of its own, five
# seeds per condition, two genomes, every timing on one recorded machine
# (see README.md).
#
# Usage: ./run.sh <step> ...   (or ./run.sh all: every step but timings
# and compression)
#
#   env         the conda environment of the trimmers (envs/trimmers.yml)
#               in .conda/trimmers, and dorado (not a conda package) in
#               tools/
#   bin         flucut built at FLUCUT_COMMIT from a clean tree, copied to
#               bin/flucut with its commit; the scripts of code/benchmark
#               at BENCHMARK_COMMIT copied to bin/benchmark/
#   genomes     the two genomes simulated (genomes.tsv): genomes/far.fasta
#               (benchmark/simulation/make-genome.sh) and genomes/near.fasta,
#               read from the run NEAR_RUN (scripts/near_genome.py: its
#               reads trimmed by cutadapt and by flucut, assembled by IRMA
#               with the elongation, genomes/near_irma/;
#               results/near_genome_check.tsv); results/genome_identity.tsv:
#               each segment against its closest built-in reference
#   simulate    the reads of every condition of conditions.tsv and every
#               seed (SEEDS, TUNING_SEED), sim/<condition>/seed<N>; and
#               the reads of the error series (ERROR_RATES), far genome,
#               random flanks, sim/errors/e<rate>/seed<N>
#   tune        every parameter set of the grid of each tuned tool
#               (trimmers.py grid) on the reads of the tuning seed:
#               results/tuning/scores.tsv, results/tuning/chosen.tsv
#   trim        every configuration of configs.tsv on every set of reads:
#               trim/<condition>/seed<N>/<config>.sh (the commands run)
#               and <config>/ (the trimmed reads and the files of the
#               tool); a trimming whose commands have not changed is not
#               made again, and an IRMA run (consensus) only when its
#               trimmed reads are newer. ONLY_CONFIGS="<config> ..."
#               restricts trim, score and consensus to some configurations
#   score       results/reads.tsv: score_reads.py of every trimming
#   consensus   IRMA FLU-minion with the reference elongation on every
#               trimming, irma/<condition>/seed<N>/<config>;
#               results/consensus.tsv: compare_consensus.py, amended and
#               majority consensus, by segment, with the codon of the site
#   flucut      results/flucut_choices.tsv: the scheme, platform and
#               error allowance flucut chose in each run (its JSON
#               summary); results/platform_check.tsv: the reads of the
#               default against those of -p nanopore
#   errors      flucut on the error series, also with a fixed error
#               allowance of 0.2: results/error_rates.tsv
#   timings     time and memory of every configuration on TIMING_SETS,
#               the reads of seed 1 repeated TIMING_COPIES times, on
#               TIMING_THREADS threads confined to the quietest processors,
#               TIMING_REPS rounds: timings/ (see README.md); run it
#               alone, on a machine as quiet as can be had
#   compression the cost of compressing the output of flucut, by
#               --compress-level and threads, measured as the timings:
#               results/compression.tsv; run it alone, as the timings
#   tables      results/*_summary.tsv: median and range over the seeds
#   manuscript  ../manuscript_draft/tab02_trimmers.tex, tabS08.tex,
#               tabS09.tex
#   versions    results/versions.tsv and results/environment.yml
#
# Everything is written sorted, so that two runs of a step give the same
# tables.

set -euo pipefail
cd "$(dirname "$0")"
HERE=$PWD
PROJECT=/home/baia/prj/flucut
REPO=${REPO:-$PROJECT/code}
FLUCUT_COMMIT=${FLUCUT_COMMIT:-2985bd15}
BENCHMARK_COMMIT=${BENCHMARK_COMMIT:-origin/main}
DORADO_VERSION=${DORADO_VERSION:-2.1.2}
IRMA_HOME=${IRMA_HOME:-/home/virology/users/jurre/software/irma-v1.4.0/flu-amd}
SEEDS=${SEEDS:-1 2 3 4 5}
TUNING_SEED=${TUNING_SEED:-101}
NEAR_RUN=${NEAR_RUN:-SRR36760543}
NEAR_READS=${NEAR_READS:-$PROJECT/trimmer_benchmark_runs/reads/$NEAR_RUN/$NEAR_RUN.fastq.gz}
BUILTIN=${BUILTIN:-$HOME/.cache/flucut/flu-ab-references-v3-v1.fasta}
# the condition of Table 2 (the others are in Table S9)
MAIN_CONDITION=${MAIN_CONDITION:-near_flanks}
ERROR_RATES=${ERROR_RATES:-0.01 0.02 0.08 0.12}
JOBS=${JOBS:-8}
THREADS=${THREADS:-4}
IRMA_THREADS=${IRMA_THREADS:-4}
TIMING_SETS=${TIMING_SETS:-far_flanks far_barcoded near_flanks}
TIMING_COPIES=${TIMING_COPIES:-10}
TIMING_THREADS=${TIMING_THREADS:-4}
TIMING_REPS=${TIMING_REPS:-5}
TIMING_DIR=${TIMING_DIR:-/dev/shm/flucut-trimmer-timings-$USER}
export LC_ALL=C
export PATH=$HERE/bin:$HERE/.conda/trimmers/bin:$PATH
PY=$HERE/.conda/trimmers/bin/python
B=$HERE/bin/benchmark
export HERE PY B THREADS IRMA_THREADS

# the conditions: condition, genome, kind, options of simulate.py
conditions() { grep -v '^#' conditions.tsv | awk -F'\t' 'NR > 1'; }
kind_of() { conditions | awk -F'\t' -v c="$1" '$1 == c { print $3 }'; }
export -f conditions kind_of

step_env() {
  [ -x .conda/trimmers/bin/cutadapt ] ||
    mamba env create -y -p .conda/trimmers -f envs/trimmers.yml
  local d=tools/dorado-$DORADO_VERSION-linux-x64
  if [ ! -x "$d/bin/dorado" ]; then
    mkdir -p tools
    curl -sSfL -o "$d.tar.gz" \
      "https://cdn.oxfordnanoportal.com/software/analysis/$(basename "$d").tar.gz"
    tar -xzf "$d.tar.gz" -C tools
    rm "$d.tar.gz"
  fi
  mkdir -p bin
  ln -sfn "../$d/bin/dorado" bin/dorado
  ln -sfn "$IRMA_HOME/IRMA_RES/scripts/irma-core_Linux_x86_64" bin/irma-core
}

step_bin() {
  local tmp
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' RETURN
  git -C "$REPO" archive "$FLUCUT_COMMIT" | tar -x -C "$tmp"
  make -C "$tmp" -j "$THREADS" bin/flucut > logs/flucut_build.log 2>&1
  cp "$tmp/bin/flucut" bin/flucut
  git -C "$REPO" rev-parse "$FLUCUT_COMMIT" > bin/flucut.commit
  rm -rf bin/benchmark
  mkdir -p bin/benchmark
  git -C "$REPO" archive "$BENCHMARK_COMMIT" benchmark | tar -x -C bin
  git -C "$REPO" rev-parse "$BENCHMARK_COMMIT" > bin/benchmark/commit
  echo "flucut $(cat bin/flucut.commit), benchmark $(cat bin/benchmark/commit)"
}

step_genomes() {
  mkdir -p genomes results
  if [ ! -s genomes/far/genome.fasta ]; then
    bash "$B/simulation/make-genome.sh" genomes/far
  fi
  ln -sfn far/genome.fasta genomes/far.fasta
  # the near genome: the run trimmed by cutadapt (the untailed primer
  # cores, every primer base removed) and by flucut, each assembled by
  # IRMA with the elongation
  local d=genomes/near_irma
  mkdir -p "$d"
  if [ ! -s "$d/trim_cutadapt/reads.fastq.gz" ]; then
    rm -rf "$d/trim_cutadapt" "$d/trim_flucut"
    mkdir -p "$d/trim_cutadapt"
    cutadapt -j "$THREADS" -e 0.15 --revcomp -n 2 -m 50 -g AGCRAAAGCAGG \
      -a CCTTGTTTCTACT -o "$d/trim_cutadapt/reads.fastq.gz" "$NEAR_READS" \
      > "$d/trim_cutadapt/cutadapt.log"
    flucut -q -j "$THREADS" -o "$d/trim_flucut" "$NEAR_READS"
  fi
  local arm
  for arm in cutadapt flucut; do
    local reads
    reads=$(ls "$d/trim_$arm"/*.fastq.gz)
    if [ ! -d "$d/irma_$arm/amended_consensus" ]; then
      rm -rf "${d:?}/irma_$arm"
      NSLOTS=$IRMA_THREADS bin/irma FLU-minion "$reads" "$d/irma_$arm" \
        -c envs/irma_elongation.sh > "$d/irma_$arm.log" 2>&1
    fi
  done
  "$PY" -I scripts/near_genome.py "$NEAR_RUN" "$d/irma_cutadapt" \
    "$d/irma_flucut" genomes/near.fasta results/near_genome_check.tsv
  "$PY" -I scripts/genome_identity.py "$BUILTIN" far=genomes/far.fasta \
    near=genomes/near.fasta > results/genome_identity.tsv
}

simulate_one() {
  local out=$1 genome=$2 seed=$3
  shift 3
  [ -s "$out/truth.tsv.gz" ] && return
  "$PY" -I "$B/simulation/simulate.py" "$genome" "$out" --seed "$seed" "$@" \
    > "$out.log" 2>&1
}
export -f simulate_one

step_simulate() {
  local seed rate
  conditions | while IFS=$'\t' read -r cond genome _ options; do
    for seed in $SEEDS $TUNING_SEED; do
      mkdir -p "sim/$cond"
      # shellcheck disable=SC2086
      echo "sim/$cond/seed$seed genomes/$genome.fasta $seed $options"
    done
  done | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'simulate_one "$@"' _
  for rate in $ERROR_RATES; do
    mkdir -p "sim/errors/e$rate"
    for seed in $SEEDS; do
      echo "sim/errors/e$rate/seed$seed genomes/far.fasta $seed --error-rate $rate"
    done
  done | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'simulate_one "$@"' _
}

# the script of one trimming: <script> <outdir> <simdir> <family>
# <params> <threads> (<simdir> relative to here, or absolute)
write_script() {
  local script=$1 out=$2 sim=$3 family=$4 params=$5 threads=$6 barcodes=
  [ "${sim:0:1}" = / ] || sim=$HERE/$sim
  [ -e "$sim/barcodes.fasta" ] && barcodes=$sim/barcodes.fasta
  "$PY" -I "$B/trimmers/trimmers.py" script "$family" "$out" \
    "$sim/reads.fastq.gz" --genome "$sim/genome.fasta" \
    --barcodes "$barcodes" --threads "$threads" --params "$params" |
    # (the builds, so that a trimming is made again with another one)
    sed "1a # flucut $(cat "$HERE/bin/flucut.commit"), benchmark $(cat "$HERE/bin/benchmark/commit")" \
    > "$script"
}
export -f write_script

# one parameter set of the tuning: <kind> <genome> <condition> <family>
# <params>; its script, log and score in tuning/<condition>/<family>/,
# named after the parameters
tune_one() {
  local kind=$1 genome=$2 cond=$3 family=$4
  shift 4
  local params="$*" dir=tuning/$cond/$family index
  index=$(echo "$*" | tr ' =' '_-')
  local sim=sim/$cond/seed$TUNING_SEED
  [ -s "$dir/$index.score" ] && return
  mkdir -p "$dir"
  write_script "$dir/$index.sh" "$HERE/$dir/$index" "$sim" "$family" \
    "$params" 1
  bash "$dir/$index.sh" > "$dir/$index.log" 2>&1
  "$PY" -I "$B/scoring/score_reads.py" "$sim" "$dir/$index/trimmed.fastq.gz" x \
    --no-header | cut -f2- |
    awk -v p="$kind	$genome	$family	$params" '{ print p "\t" $0 }' \
    > "$dir/$index.score"
  rm -rf "${dir:?}/$index"
}
export -f tune_one
export TUNING_SEED

step_tune() {
  local families
  families=$("$PY" -I scripts/configs.py tuned configs.tsv | cut -f2 | sort -u)
  mkdir -p results/tuning
  conditions | while IFS=$'\t' read -r cond genome kind _; do
    for family in $families; do
      "$PY" -I "$B/trimmers/trimmers.py" grid "$family" |
        sed "s/^/$kind $genome $cond $family /"
    done
  done | sed "s/ *$//" > results/tuning/jobs.txt
  xargs -P "$JOBS" -L 1 bash -c 'tune_one "$@"' _ < results/tuning/jobs.txt
  # the scores of the parameter sets of the grids (not of others tried
  # before)
  {
    printf 'kind\tgenome\tfamily\tparams\t'
    "$PY" -I "$B/scoring/score_reads.py" --columns
    while read -r _ _ cond family params; do
      cat "tuning/$cond/$family/$(echo "$params" | tr ' =' '_-').score"
    done < results/tuning/jobs.txt | sort
  } > results/tuning/scores.tsv
  "$PY" -I scripts/choose_tuned.py configs.tsv results/tuning/scores.tsv \
    > results/tuning/chosen.tsv
}

# one trimming: <condition> <seed> <config>
trim_one() {
  local cond=$1 seed=$2 config=$3 dir=trim/$1/seed$2 fp family params
  fp=$("$PY" -I scripts/configs.py params configs.tsv \
       results/tuning/chosen.tsv "$config" "$(kind_of "$cond")")
  family=${fp%%$'\t'*}
  params=${fp#*$'\t'}
  mkdir -p "$dir"
  write_script "$dir/$config.sh.new" "$HERE/$dir/$config" \
    "sim/$cond/seed$seed" "$family" "$params" "$THREADS"
  # (done already, with the same commands)
  if cmp -s "$dir/$config.sh.new" "$dir/$config.sh" &&
      [ -s "$dir/$config/trimmed.fastq.gz" ]; then
    rm "$dir/$config.sh.new"
    return
  fi
  mv "$dir/$config.sh.new" "$dir/$config.sh"
  bash "$dir/$config.sh" > "$dir/$config.log" 2>&1 ||
    echo "failed: $dir/$config (see $dir/$config.log)" >&2
}
export -f trim_one

# every trimming of the sets of reads: condition seed config (only the
# configurations of ONLY_CONFIGS, if given)
trimmings() {
  local seed
  conditions | while IFS=$'\t' read -r cond _ kind _; do
    for seed in $SEEDS; do
      "$PY" -I scripts/configs.py list configs.tsv "$kind" |
        { if [ -n "${ONLY_CONFIGS:-}" ]; then
            grep -xF -f <(tr ' ' '\n' <<< "$ONLY_CONFIGS") || true
          else cat; fi; } |
        sed "s/^/$cond $seed /"
    done
  done
}

step_trim() {
  trimmings | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _
}

score_one() {
  local cond=$1 seed=$2 config=$3 dir=trim/$1/seed$2
  "$PY" -I "$B/scoring/score_reads.py" "sim/$cond/seed$seed" \
    "$dir/$config/trimmed.fastq.gz" "$cond	$seed	$config" --no-header \
    > "$dir/$config.score"
}
export -f score_one

step_score() {
  trimmings | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'score_one "$@"' _
  {
    printf 'condition\tseed\tconfig\t'
    "$PY" -I "$B/scoring/score_reads.py" --columns
    trimmings | while read -r cond seed config; do
      cat "trim/$cond/seed$seed/$config.score"
    done | sort
  } > results/reads.tsv
}

irma_one() {
  local cond=$1 seed=$2 config=$3 out=irma/$1/seed$2/$3
  local sim=sim/$1/seed$2
  # (done already, from the same trimmed reads)
  if [ ! "$out.consensus" -nt "trim/$cond/seed$seed/$config/trimmed.fastq.gz" ]
  then
    rm -rf "$out"
    mkdir -p "irma/$cond/seed$seed"
    NSLOTS=$IRMA_THREADS bin/irma FLU-minion \
      "trim/$cond/seed$seed/$config/trimmed.fastq.gz" "$out" \
      -c envs/irma_elongation.sh > "$out.log" 2>&1 || true
    rm -rf "$out/intermediate" "$out/figures"
    {
      "$PY" -I "$B/scoring/compare_consensus.py" --no-header "$sim" "$out" x |
        cut -f2- | sed 's/^/amended\t/'
      "$PY" -I "$B/scoring/compare_consensus.py" --plain --no-header "$sim" "$out" x |
        cut -f2- | sed 's/^/majority\t/'
    } | sed "s/^/$cond	$seed	$config	/" > "$out.consensus"
  fi
}
export -f irma_one

step_consensus() {
  trimmings | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'irma_one "$@"' _
  {
    printf 'condition\tseed\tconfig\tconsensus\t'
    "$PY" -I "$B/scoring/compare_consensus.py" --columns
    trimmings | while read -r cond seed config; do
      cat "irma/$cond/seed$seed/$config.consensus"
    done | sort
  } > results/consensus.tsv
}

step_flucut() {
  find trim -path '*/flucut*/flucut/flucut_summary.json' | sort |
    "$PY" -I scripts/flucut_choices.py > results/flucut_choices.tsv
  # -p nanopore against the default (-p auto), seed 1 of each condition
  local cond
  {
    printf 'condition\tseed\tplatform_auto\treads_identical\n'
    for cond in $(conditions | cut -f1); do
      local out=platform_check/$cond
      rm -rf "$out"
      mkdir -p "$out"
      flucut -q -j "$THREADS" -p nanopore -o "$out" \
        "sim/$cond/seed1/reads.fastq.gz"
      local same=no
      cmp -s <(gzip -dc "$out/reads.fastq.gz") \
        <(gzip -dc "trim/$cond/seed1/flucut/flucut/reads.fastq.gz") && same=yes
      printf '%s\t1\t%s\t%s\n' "$cond" "$("$PY" -c 'import json, sys
print(json.load(open(sys.argv[1]))["settings"]["platform"])' \
        "trim/$cond/seed1/flucut/flucut/flucut_summary.json")" "$same"
    done
  } > results/platform_check.tsv
}

error_one() {
  local rate=$1 seed=$2 config=$3 dir=errors/e$1/seed$2 fp
  local sim=sim/errors/e$rate/seed$seed
  [ "$rate" = 0.04 ] && sim=sim/far_flanks/seed$seed
  fp=$("$PY" -I scripts/configs.py params configs.tsv \
       results/tuning/chosen.tsv "$config" flanks)
  mkdir -p "$dir"
  write_script "$dir/$config.sh" "$HERE/$dir/$config" "$sim" \
    "${fp%%$'\t'*}" "${fp#*$'\t'}" "$THREADS"
  bash "$dir/$config.sh" > "$dir/$config.log" 2>&1
  {
    "$PY" -I "$B/scoring/score_reads.py" "$sim" "$dir/$config/trimmed.fastq.gz" \
      "$rate	$seed	$config" --no-header | tr -d '\n'
    "$PY" -c 'import json, sys
e = json.load(open(sys.argv[1]))["settings"]["max_errors"]
print("\t%s\t%s" % (e["value"], e.get("error_rate", "NA")))' \
      "$dir/$config/flucut/flucut_summary.json"
  } > "$dir/$config.score"
}
export -f error_one

step_errors() {
  local rate seed config
  for rate in $ERROR_RATES 0.04; do
    for seed in $SEEDS; do
      for config in flucut flucut-r-off-a flucut-true-genome flucut-e0.2 \
          flucut-r-off-a-e0.2; do
        echo "$rate $seed $config"
      done
    done
  done | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'error_one "$@"' _
  {
    printf 'error_rate\tseed\tconfig\t%s\tmax_errors\tmeasured_error_rate\n' \
      "$("$PY" -I "$B/scoring/score_reads.py" --columns)"
    find errors -name '*.score' -print0 | sort -z | xargs -0 cat | sort
  } > results/error_rates.tsv
}

step_timings() {
  TIMING_DIR=$TIMING_DIR TIMING_SETS=$TIMING_SETS \
    TIMING_COPIES=$TIMING_COPIES TIMING_THREADS=$TIMING_THREADS \
    TIMING_REPS=$TIMING_REPS bash scripts/timings.sh
}

step_compression() {
  TIMING_DIR=$TIMING_DIR TIMING_COPIES=$TIMING_COPIES \
    TIMING_THREADS=$TIMING_THREADS bash scripts/compression.sh
}

step_tables() {
  "$PY" -I scripts/summarise.py results
}

step_manuscript() {
  "$PY" -I scripts/manuscript_tables.py . "$PROJECT/manuscript_draft" \
    "$MAIN_CONDITION"
}

step_versions() {
  export BUILTIN NEAR_RUN NEAR_READS SEEDS TUNING_SEED ERROR_RATES IRMA_HOME
  "$PY" -I scripts/versions.py > results/versions.tsv
  mamba env export -p .conda/trimmers --no-builds |
    grep -v '^prefix:' > results/environment.yml
}

[ $# -gt 0 ] || { sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
mkdir -p logs
for step in "$@"; do
  if [ "$step" = all ]; then
    set -- env bin genomes simulate tune trim score consensus flucut errors \
      tables manuscript versions
    for s in "$@"; do
      echo "== $s $(date -u +%FT%TZ)"
      "step_$s" 2>&1 | tee "logs/$s.log"
    done
    break
  fi
  echo "== $step $(date -u +%FT%TZ)"
  "step_$step" 2>&1 | tee "logs/$step.log"
done
