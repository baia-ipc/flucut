#!/bin/bash
# flucut and the other primer trimmers on simulated reads whose origin
# is known for every base: every comparator tuned on reads of its own,
# several seeds per set of reads, the trimmed reads scored against the
# truth and assembled by IRMA, the consensus compared with the true
# genome, and the time and memory of every configuration on one
# recorded machine (see README.md).
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   env          the conda environment of the trimmers (envs/trimmers.yml)
#   bin          work/bin/: flucut (built at flucut_commit of the
#                settings, or FLUCUT, whose commit FLUCUT_COMMIT may give)
#                with its commit or checksum, and launchers of
#                IRMA, IRMA-core and dorado (the programs of the dataset)
#   genomes      results/genome_identity.tsv: each segment of each genome
#                against its closest built-in reference of flucut
#   simulate     the reads of every set of the dataset for every seed and
#                the tuning seed, work/sim/<set>/seed<N>; and the error
#                series, work/sim/errors/e<rate>/seed<N>
#   tune         every parameter set of the grid of each tuned tool
#                (trimmers.py grid) on the reads of the tuning seed:
#                results/tuning/scores.tsv and chosen.tsv
#   trim         every configuration on every set of reads:
#                work/trim/<set>/seed<N>/<config>.sh (the commands) and
#                <config>/ (the trimmed reads); a trimming whose commands
#                have not changed is not made again. ONLY_CONFIGS="<config>
#                ..." restricts trim, score and consensus to some
#                configurations
#   score        results/reads.tsv: the trimmed reads against the truth
#   consensus    IRMA with the reference elongation on every trimming,
#                work/irma/<set>/seed<N>/<config>; results/consensus.tsv:
#                the amended and majority consensus against the true
#                genome, by segment (an IRMA run is made again only when
#                its trimmed reads are newer)
#   flucut       results/flucut_choices.tsv: the scheme, platform and
#                error allowance flucut chose in each run;
#                results/platform_check.tsv: its reads with -p nanopore
#                against those of its default
#   errors       the error configurations on the error series:
#                results/error_rates.tsv
#   irma_modes   IRMA as it is and with the elongation, on the reads of
#                some configurations: results/irma_modes.tsv
#   coverage     IRMA as it is at a few reads per segment:
#                results/coverage.tsv
#   timings      time and memory of every configuration, confined to the
#                quietest processors: results/timings/; run it alone, on
#                a machine as quiet as can be had
#   compression  the cost of compressing flucut's output, timed as the
#                trimmers: results/compression.tsv; run it alone
#   tables       results/*_summary.tsv: median and range over the seeds
#   manuscript   results/manuscript/: trimmers.tex (every configuration
#                on the main set), trimmer_commands.tex (the commands and
#                parameters), trimmers_all.tex (every set, and the error
#                series)
#   versions     results/versions.tsv: the programs and their versions
#   reuse        (not run by default) the work of an earlier output
#                directory, REUSE_FROM, that does not depend on flucut:
#                the simulations, the tuning, and the trimmings and IRMA
#                runs of the other configurations (untrimmed among them),
#                copied with their times, so that trim and consensus
#                redo only what a new build of flucut changes; the
#                copied runs are listed in results/reused.tsv
#
# Without steps, every step is run but timings and compression.
#
# The dataset gives the sets of reads (samples.tsv: sample, genome,
# genome_path, kind, simulate_options, kind_caption), the genomes
# (resources: genomes, a table with label, source, caption) and the
# programs (tools: irma, irma_core, dorado). The settings give the
# configurations compared (configs.tsv), the seeds, the error series
# and the timings.

source "$(dirname "$0")/../../studies/lib/study.sh"
source "$(dirname "$0")/scripts/jobs.sh"
STEPS=(env bin genomes simulate tune trim score consensus flucut errors
       irma_modes coverage timings compression tables manuscript versions
       reuse)
DEFAULT_STEPS=(env bin genomes simulate tune trim score consensus flucut
               errors irma_modes coverage tables manuscript versions)

study_requirements() {
  dataset_require sample,genome,genome_path,kind,simulate_options \
    genomes irma,irma_core,dorado
}

# the settings every step uses, and the programs in the PATH
study_setup() {
  local dir
  dir=$(dirname "$SETTINGS")
  CONFIGS=$(settings_get configurations)
  [ "${CONFIGS:0:1}" = / ] || CONFIGS=$dir/$CONFIGS
  CHOSEN=$OUT/results/tuning/chosen.tsv
  W=$OUT/work
  SCRIPTS=$STUDY_DIR/scripts
  BENCH=$STUDY_DIR/..
  read_simulation_dir=$REPO/eval-tools/read-simulation
  READ_SIMULATION=${READ_SIMULATION:-$read_simulation_dir/read-simulation}
  THREADS=$(settings_get threads)
  IRMA_THREADS=$(settings_get irma_threads)
  TUNING_SEED=$(settings_get tuning_seed)
  ERROR_SET=$(settings_get error_set)
  ERROR_SET_RATE=$(settings_get error_set_rate)
  TRIMMERS_ENV=${TRIMMERS_ENV:-$(dirname "$REPO")/.conda/trimmers}
  export PATH=$W/bin:$TRIMMERS_ENV/bin:$PATH
  export CONFIGS CHOSEN W SCRIPTS BENCH READ_SIMULATION THREADS \
    IRMA_THREADS TUNING_SEED ERROR_SET ERROR_SET_RATE TRIMMERS_ENV
}

# the sets of reads: set, genome, genome_path, kind, simulate_options
read_sets() {
  dataset_samples sample,genome,genome_path,kind,simulate_options
}
kind_of() { read_sets | awk -F'\t' -v s="$1" '$1 == s { print $4 }'; }
export -f kind_of read_sets dataset_samples

step_env() {
  [ -x "$TRIMMERS_ENV/bin/cutadapt" ] ||
    mamba env create -y -q -p "$TRIMMERS_ENV" -f "$STUDY_DIR/envs/trimmers.yml"
}

step_bin() {
  local commit tmp
  mkdir -p "$W/bin"
  commit=$(settings_get flucut_commit "")
  if [ -n "$commit" ]; then
    tmp=$(mktemp -d)
    git -C "$REPO" archive "$commit" | tar -x -C "$tmp"
    make -C "$tmp" -j "$THREADS" bin/flucut > "$OUT/logs/flucut_build.log" 2>&1
    cp "$tmp/bin/flucut" "$W/bin/flucut"
    git -C "$REPO" rev-parse "$commit" > "$W/bin/flucut.commit"
    rm -rf "$tmp"
  else
    # (the program does not know its commit: FLUCUT_COMMIT may name it)
    cp "$FLUCUT" "$W/bin/flucut"
    echo "${FLUCUT_COMMIT:-sha256:$(sha256sum < "$FLUCUT" | cut -d' ' -f1)}" \
      > "$W/bin/flucut.commit"
  fi
  write_launchers "$W/bin" "$(dataset_tool irma)" "$(dataset_tool irma_core)" \
    "$(dataset_tool dorado)"
  echo "flucut $(cat "$W/bin/flucut.commit")"
}

step_genomes() {
  local args=()
  while IFS=$'\t' read -r label path; do
    args+=("$label=$path")
  done < <(read_sets | cut -f2,3 | sort -u)
  "$PYTHON" -I "$SCRIPTS/genome_identity.py" "$(builtin_references)" \
    "${args[@]}" > "$OUT/results/genome_identity.tsv"
}

step_simulate() {
  local seed rate
  read_sets | while IFS=$'\t' read -r set _ path _ options; do
    mkdir -p "$W/sim/$set"
    for seed in $(settings_get seeds) $(settings_get tuning_seed); do
      echo "$W/sim/$set/seed$seed $path $seed $options"
    done
  done | sed "s/ *$//" | xargs -P "$JOBS" -L 1 bash -c 'simulate_one "$@"' _
  local genome options
  genome=$(read_sets | awk -F'\t' -v s="$ERROR_SET" '$1 == s { print $3 }')
  options=$(read_sets | awk -F'\t' -v s="$ERROR_SET" '$1 == s { print $5 }')
  for rate in $(settings_get error_rates); do
    mkdir -p "$W/sim/errors/e$rate"
    for seed in $(settings_get seeds); do
      echo "$W/sim/errors/e$rate/seed$seed $genome $seed $options" \
        "--error-rate $rate"
    done
  done | sed "s/  */ /g; s/ *$//" |
    xargs -P "$JOBS" -L 1 bash -c 'simulate_one "$@"' _
}

step_tune() {
  local families
  families=$("$PYTHON" -I "$SCRIPTS/configs.py" tuned "$CONFIGS" |
             cut -f2 | sort -u)
  mkdir -p "$OUT/results/tuning"
  read_sets | while IFS=$'\t' read -r set genome _ kind _; do
    for family in $families; do
      "$PYTHON" -I "$STUDY_DIR/trimmers.py" grid "$family" |
        sed "s/^/$kind $genome $set $family /"
    done
  done | sed "s/ *$//" > "$W/tuning_jobs.txt"
  xargs -P "$JOBS" -L 1 bash -c 'tune_one "$@"' _ < "$W/tuning_jobs.txt"
  # the scores of the parameter sets of the grids (not of others tried
  # before)
  {
    printf 'kind\tgenome\tfamily\tparams\t'
    "$PYTHON" -I "$READ_SIMULATION" score-reads --columns
    while read -r _ _ set family params; do
      cat "$W/tuning/$set/$family/$(echo "$params" | tr ' =' '_-').score"
    done < "$W/tuning_jobs.txt" | sort
  } > "$OUT/results/tuning/scores.tsv"
  "$PYTHON" -I "$SCRIPTS/choose_tuned.py" "$CONFIGS" \
    "$OUT/results/tuning/scores.tsv" > "$CHOSEN"
}

step_trim() {
  trimmings | xargs -P "$JOBS" -L 1 bash -c 'trim_one "$@"' _
}

step_score() {
  trimmings | xargs -P "$JOBS" -L 1 bash -c 'score_one "$@"' _
  {
    printf 'condition\tseed\tconfig\t'
    "$PYTHON" -I "$READ_SIMULATION" score-reads --columns
    trimmings | while read -r set seed config; do
      cat "$W/trim/$set/seed$seed/$config.score"
    done | sort
  } > "$OUT/results/reads.tsv"
}

step_consensus() {
  trimmings | xargs -P "$JOBS" -L 1 bash -c 'consensus_one "$@"' _
  {
    printf 'condition\tseed\tconfig\tconsensus\t'
    "$PYTHON" -I "$READ_SIMULATION" score-consensus --columns
    trimmings | while read -r set seed config; do
      cat "$W/irma/$set/seed$seed/$config.consensus"
    done | sort
  } > "$OUT/results/consensus.tsv"
}

step_flucut() {
  (cd "$W" && find trim -path '*/flucut*/flucut/flucut_summary.json' | sort |
    "$PYTHON" -I "$SCRIPTS/flucut_choices.py") \
    > "$OUT/results/flucut_choices.tsv"
  # -p nanopore against the default (-p auto), seed 1 of each set
  {
    printf 'condition\tseed\tplatform_auto\treads_identical\n'
    read_sets | cut -f1 | xargs -L 1 bash -c 'platform_one "$@"' _
  } > "$OUT/results/platform_check.tsv"
}

step_errors() {
  local rate seed config
  for rate in $(settings_get error_rates) "$ERROR_SET_RATE"; do
    for seed in $(settings_get seeds); do
      for config in $(settings_get error_configs); do
        echo "$rate $seed $config"
      done
    done
  done | xargs -P "$JOBS" -L 1 bash -c 'error_one "$@"' _
  {
    printf 'error_rate\tseed\tconfig\t%s\tmax_errors\tmeasured_error_rate\n' \
      "$("$PYTHON" -I "$READ_SIMULATION" score-reads --columns)"
    find "$W/errors" -name '*.score' -print0 | sort -z | xargs -0 cat | sort
  } > "$OUT/results/error_rates.tsv"
}

step_irma_modes() {
  local set seed config mode
  set=$(settings_get irma_modes.set)
  seed=$(settings_get irma_modes.seed)
  for config in $(settings_get irma_modes.configs); do
    for mode in as_is elongation; do
      echo "$set $seed $config $mode"
    done
  done | xargs -P "$JOBS" -L 1 bash -c 'irma_mode_one "$@"' _
  {
    printf 'condition\tseed\tconfig\tirma\tconsensus\t'
    "$PYTHON" -I "$READ_SIMULATION" score-consensus --columns
    cat "$W/irma_modes"/*/*.consensus | sort
  } > "$OUT/results/irma_modes.tsv"
}

step_coverage() {
  local set n seed config
  set=$(settings_get coverage.set)
  for n in $(settings_get coverage.reads_per_segment); do
    for seed in $(settings_get coverage.seeds); do
      for config in $(settings_get coverage.configs); do
        echo "$set $n $seed $config"
      done
    done
  done | xargs -P "$JOBS" -L 1 bash -c 'coverage_one "$@"' _
  {
    printf 'condition\treads_per_segment\tseed\tconfig\tconsensus\t'
    "$PYTHON" -I "$READ_SIMULATION" score-consensus --columns
    cat "$W/coverage"/n*/seed*/*.consensus | sort
  } > "$OUT/results/coverage.tsv"
}

step_timings() {
  TIMING_SETS=$(settings_get timings.sets) \
    TIMING_COPIES=$(settings_get timings.copies) \
    TIMING_THREADS=$(settings_get timings.threads) \
    TIMING_REPS=$(settings_get timings.rounds) \
    TIMING_DIR=${MEMORY_DIR:-/dev/shm}/flucut-trimmer-timings-$USER \
    bash "$SCRIPTS/timings.sh"
}

step_compression() {
  COMPRESSION_SET=$(settings_get main_set) \
    TIMING_COPIES=$(settings_get timings.copies) \
    TIMING_THREADS=$(settings_get timings.threads) \
    TIMING_DIR=${MEMORY_DIR:-/dev/shm}/flucut-trimmer-timings-$USER \
    bash "$SCRIPTS/compression.sh"
}

step_reuse() {
  local from=${REUSE_FROM:?reuse: set REUSE_FROM to an earlier output directory}
  local fw=$from/work path config
  [ -d "$fw/sim" ] || { echo "reuse: no $fw/sim" >&2; return 1; }
  mkdir -p "$W"
  cp -a "$fw/sim" "$fw/tuning" "$W/"
  # the configurations of other tools, as path prefixes of the work
  local others
  others=$(awk -F'\t' '!/^#/ && $1 != "name" && $2 != "flucut" { print $1 }' \
           "$CONFIGS")
  {
    printf 'kind\tpath\n'
    for config in $others; do
      (cd "$fw" && find trim irma irma_modes coverage -mindepth 1 -maxdepth 3 \
         \( -name "$config" -o -name "$config.*" -o -name "irma_$config" \
            -o -name "irma_$config.*" \) -prune -print 2>/dev/null || true)
    done | sort | while read -r path; do
      mkdir -p "$W/$(dirname "$path")"
      cp -a "$fw/$path" "$W/$path"
      printf '%s\t%s\n' "$(cut -d/ -f1 <<< "$path")" "$path"
    done
    # the simulations of the coverage series
    (cd "$fw" && find coverage -mindepth 3 -maxdepth 3 -name sim 2>/dev/null ||
       true) |
      sort | while read -r path; do
        mkdir -p "$W/$(dirname "$path")"
        cp -a "$fw/$path" "$W/$path"
        printf 'sim\t%s\n' "$path"
      done
  } > "$OUT/results/reused.tsv"
  echo "reused from $from: $(($(wc -l < "$OUT/results/reused.tsv") - 1)) paths"
}
step_tables() {
  "$PYTHON" -I "$SCRIPTS/summarise.py" "$OUT/results"
}

step_manuscript() {
  mkdir -p "$OUT/results/manuscript"
  "$PYTHON" -I "$SCRIPTS/manuscript_tables.py" "$OUT" "$CONFIGS" \
    "$(dataset_get samples)" "$(dataset_get resources.genomes)" \
    "$SETTINGS" "$OUT/results/manuscript"
}

step_versions() {
  BUILTIN=$(builtin_references) SEEDS=$(settings_get seeds) \
    TUNING_SEED=$(settings_get tuning_seed) \
    ERROR_RATES=$(settings_get error_rates) IRMA=$(dataset_tool irma) \
    GENOMES=$(dataset_get resources.genomes) \
    "$PYTHON" -I "$SCRIPTS/versions.py" "$OUT" > "$OUT/results/versions.tsv"
}

# flucut's built-in references (the settings may name ~ or variables)
builtin_references() { eval echo "$(settings_get builtin_references)"; }

# every trimming of the sets of reads: set seed config (only the
# configurations of ONLY_CONFIGS, if given)
trimmings() {
  local seed
  read_sets | while IFS=$'\t' read -r set _ _ kind _; do
    for seed in $(settings_get seeds); do
      "$PYTHON" -I "$SCRIPTS/configs.py" list "$CONFIGS" "$kind" |
        { if [ -n "${ONLY_CONFIGS:-}" ]; then
            grep -xF -f <(tr ' ' '\n' <<< "$ONLY_CONFIGS") || true
          else cat; fi; } |
        sed "s/^/$set $seed /"
    done
  done
}

study_main "$@"
