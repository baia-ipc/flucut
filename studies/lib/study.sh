# Shared part of the run.sh of every evaluation (sourced, not run).
#
# A run.sh defines its steps as functions step_<name>, lists them in
# STEPS, may define study_requirements (checks of the dataset run before
# any step) and study_setup (run before the steps, in the output
# directory's shell), and ends with: study_main "$@"
#
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
# Without steps, the steps of DEFAULT_STEPS are run in order, or all the
# steps of STEPS if it is not set (a step which must be run alone, such
# as a timing, is left out of DEFAULT_STEPS). Without
# --settings, the settings.yaml of the evaluation is used (if it has one).
#
# The output directory must be new or empty, or a directory this
# evaluation has already written for the same dataset and settings (to
# run further steps or run a step again): a directory holding anything
# else is refused, so that no result is overwritten. A folder
# previous_results/ beside the run is allowed: an earlier run moved
# aside, to compare the new one with.
#
# Set for the steps:
#   STUDY_DIR   the directory of the evaluation (its run.sh)
#   STUDIES     code/studies (where this file is);  REPO: the flucut
#               repository
#   DATASET     the dataset file (absolute);  SETTINGS: the settings file
#   OUT         the output directory (absolute): results/, work/, logs/
#               (the messages of each step), run_info/
#   PYTHON      the Python of the environment (envs/analysis.yml):
#               STUDIES_PYTHON if set, else the environment made by
#               `make env` (../.conda/studies beside the repository)
#   FLUCUT      the flucut program (default: bin/flucut of REPO); an
#               evaluation that runs it calls require_flucut
#   THREADS, JOBS
# and PYTHONPATH includes lib/ (studylib), eval-tools/irma-before-after
# and eval-tools/predictions-eval, for the names of flucut's output
# (predictions_eval.flucut_names).

set -euo pipefail
export LC_ALL=C

study_usage() {
  sed -n '2,/^$/p' "$STUDY_DIR/run.sh" | sed 's/^# \{0,1\}//' >&2
  echo "steps: ${STEPS[*]}" >&2
  exit 1
}

die() { echo "${STUDY_NAME:-study}: $*" >&2; exit 1; }

# a value of the dataset file (dataset.yaml key, or resources.<name>)
dataset_get() { "$PYTHON" -m studylib.dataset get "$DATASET" "$1"; }

# the samples of the dataset: the given columns, tab-separated, sorted
# by sample; dataset_samples <columns> [<optional columns>]
dataset_samples() {
  "$PYTHON" -m studylib.dataset samples "$DATASET" --columns "$1" \
    ${2:+--optional "$2"}
}

# stop unless the dataset has these columns (and resources, and
# programs); dataset_require <columns> [<resources>] [<programs>]
dataset_require() {
  "$PYTHON" -m studylib.dataset check "$DATASET" --columns "$1" \
    ${2:+--resources "$2"} ${3:+--tools "$3"} ||
    die "the dataset lacks what this evaluation needs"
}

# a program (or database) of this machine named by the dataset file
dataset_tool() { dataset_get "tools.$1"; }

# a value of the settings file; settings_get <key> [<default>]
settings_get() {
  [ -n "$SETTINGS" ] || { [ $# -gt 1 ] && { echo "$2"; return; }; \
    die "no settings file, and no default for '$1'"; }
  "$PYTHON" -m studylib.settings get "$SETTINGS" "$1" ${2+--default "$2"}
}

# a list of the settings file; settings_list <key> <fields>
settings_list() {
  "$PYTHON" -m studylib.settings list "$SETTINGS" "$1" --fields "$2"
}

# for an evaluation that runs flucut (call it in study_requirements):
# stop unless FLUCUT is a program
require_flucut() {
  [ -x "$FLUCUT" ] && [ -s "$FLUCUT" ] ||
    die "no flucut program $FLUCUT: build it (make in $REPO) or set FLUCUT"
  FLUCUT_NEEDED=1
}

# write a table sorted below its header: sorted_table <file> < rows
sorted_table() {
  local tmp="$1.tmp"
  { IFS= read -r header; printf '%s\n' "$header"; sort; } > "$tmp"
  mv "$tmp" "$1"
}

# the files of <dir> other than previous_results/, the earlier run a
# rerun moved aside to compare with
# the files of an output folder that a new run would mix with: all but
# previous_results/ and the outputs made elsewhere that the caller put
# there before the run (KEEP: names in the folder, e.g. "dipscan", an arm
# that does not depend on flucut, reused)
study_output_files() {
  ls -A "$1" | grep -vx previous_results |
    grep -vxF -f <(printf '%s\n' ${KEEP:-} "") || true
}

study_output() {
  if [ -d "$OUT" ] && [ -n "$(study_output_files "$OUT")" ]; then
    [ -f "$OUT/run_info/run.tsv" ] ||
      die "$OUT holds files not written by an evaluation: give a new directory"
    grep -qx "evaluation"$'\t'"$STUDY_NAME" "$OUT/run_info/run.tsv" ||
      die "$OUT was written by another evaluation"
    cmp -s "$DATASET" "$OUT/run_info/dataset.yaml" ||
      die "$OUT was written for another dataset file"
    if [ -n "$SETTINGS" ]; then
      cmp -s "$SETTINGS" "$OUT/run_info/settings.yaml" ||
        die "$OUT was written with other settings"
    fi
    return
  fi
  mkdir -p "$OUT"
  study_run_info
}

# run_info/: what this output was made from and where
study_run_info() {
  local info=$OUT/run_info prefix
  mkdir -p "$info"
  cp "$DATASET" "$info/dataset.yaml"
  cp "$(dataset_get samples)" "$info/samples.tsv"
  if "$PYTHON" -m studylib.dataset get "$DATASET" isolates \
       > /dev/null 2>&1; then
    cp "$(dataset_get isolates)" "$info/isolates.tsv"
  fi
  [ -z "$SETTINGS" ] || cp "$SETTINGS" "$info/settings.yaml"
  prefix=$("$PYTHON" -c 'import sys; print(sys.prefix)')
  {
    echo -e "item\tvalue"
    echo -e "evaluation\t$STUDY_NAME"
    echo -e "dataset\t$DATASET"
    echo -e "dataset_name\t$(dataset_get name)"
    echo -e "settings\t${SETTINGS:--}"
    echo -e "repository_commit\t$(git -C "$REPO" rev-parse HEAD)"
    echo -e "repository_changes\t$(git -C "$REPO" status --porcelain \
      -- studies src metadata eval-tools benchmark | wc -l) files changed"
    if [ -n "${FLUCUT_NEEDED:-}" ]; then
      echo -e "flucut\t$FLUCUT"
      echo -e "flucut_sha256\t$(sha256sum < "$FLUCUT" | cut -d' ' -f1)"
    fi
    echo -e "python\t$prefix"
    echo -e "host\t$(hostname)"
    echo -e "processors\t$(nproc)"
    echo -e "system\t$(uname -sr)"
    echo -e "started\t$(date -Iseconds)"
  } > "$info/run.tsv"
  if command -v conda > /dev/null; then
    conda list -p "$prefix" --export > "$info/environment.txt" 2>/dev/null ||
      "$PYTHON" -m pip freeze > "$info/environment.txt"
  else
    "$PYTHON" -m pip freeze > "$info/environment.txt"
  fi
  echo -e "step\tstarted\tfinished\trepository_commit" > "$info/steps.tsv"
}

study_main() {
  STUDY_DIR=$(cd "$(dirname "${BASH_SOURCE[1]}")" && pwd)
  STUDY_NAME=$(basename "$STUDY_DIR")
  STUDIES=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
  REPO=$(dirname "$STUDIES")
  SETTINGS=
  [ -f "$STUDY_DIR/settings.yaml" ] && SETTINGS=$STUDY_DIR/settings.yaml
  while [ $# -gt 0 ]; do
    case $1 in
      --settings) [ $# -ge 2 ] || study_usage
                  SETTINGS=$(realpath "$2"); shift 2 ;;
      -h|--help) study_usage ;;
      -*) die "unknown option $1" ;;
      *) break ;;
    esac
  done
  [ $# -ge 2 ] || study_usage
  DATASET=$(realpath "$1")
  OUT=$(realpath -m "$2")
  shift 2
  local steps=("$@") s
  if [ ${#steps[@]} -eq 0 ]; then
    if declare -p DEFAULT_STEPS > /dev/null 2>&1; then
      steps=("${DEFAULT_STEPS[@]}")
    else
      steps=("${STEPS[@]}")
    fi
  fi
  for s in "${steps[@]}"; do
    [[ " ${STEPS[*]} " == *" $s "* ]] || die "no step '$s' (steps: ${STEPS[*]})"
  done
  [ -f "$DATASET" ] || die "no dataset file $DATASET"
  libs=$STUDIES/lib:$REPO/eval-tools/irma-before-after
  libs=$libs:$REPO/eval-tools/predictions-eval
  libs=$libs:$REPO/eval-tools/amplicon-classifier
  libs=$libs:$REPO/eval-tools/deletion-reads
  export PYTHONPATH=$libs${PYTHONPATH:+:$PYTHONPATH}
  PYTHON=${STUDIES_PYTHON:-$(dirname "$REPO")/.conda/studies/bin/python}
  "$PYTHON" -c 'import yaml, edlib' 2> /dev/null ||
    die "$PYTHON lacks the packages of envs/analysis.yml" \
        "(make env, or set STUDIES_PYTHON)"
  FLUCUT=${FLUCUT:-$REPO/bin/flucut}
  THREADS=${THREADS:-8}
  JOBS=${JOBS:-4}
  export PYTHON FLUCUT THREADS JOBS OUT DATASET SETTINGS STUDY_DIR REPO
  if declare -F study_requirements > /dev/null; then study_requirements; fi
  study_output
  mkdir -p "$OUT/results" "$OUT/work" "$OUT/logs"
  if declare -F study_setup > /dev/null; then study_setup; fi
  # the live report (<output>/live_report.html): at each step's start and
  # end, and every minute while it runs; a failing step leaves it showing
  # where the run stopped
  STUDY_STEPS=("${steps[@]}")
  study_live -
  trap 'study_live_stop; study_live -' EXIT
  for s in "${steps[@]}"; do
    local started
    started=$(date -Iseconds)
    echo "== $STUDY_NAME: $s" >&2
    : > "$OUT/logs/$s.log"
    study_live "$s"
    ( trap 'kill $! 2> /dev/null; exit 0' TERM
      while :; do sleep 60 & wait $!; study_live "$s"; done ) &
    STUDY_LIVE_PID=$!
    # each step's messages also in logs/<step>.log
    "step_$s" 2>&1 | tee "$OUT/logs/$s.log"
    echo -e "$s\t$started\t$(date -Iseconds)\t$(git -C "$REPO" rev-parse \
      HEAD)" >> "$OUT/run_info/steps.tsv"
    study_live_stop
  done
  # the report of the whole study, once every step has ended well
  "$PYTHON" -m studylib.study_report "$OUT" "$STUDY_DIR" "$STUDY_NAME" \
    "$(basename "$(dirname "$DATASET")")" ||
    echo "$STUDY_NAME: the study report was not written" >&2
}

# the live report with <step> running ("-": none)
study_live() {
  "$PYTHON" -m studylib.live_report "$OUT" "$STUDY_DIR" "$STUDY_NAME" \
    "$(basename "$(dirname "$DATASET")")" "$1" "${STUDY_STEPS[@]}" \
    > /dev/null 2>&1 || true
}

study_live_stop() {
  if [ -n "${STUDY_LIVE_PID:-}" ]; then
    kill "$STUDY_LIVE_PID" 2> /dev/null || true
    wait "$STUDY_LIVE_PID" 2> /dev/null || true
    STUDY_LIVE_PID=
  fi
}
