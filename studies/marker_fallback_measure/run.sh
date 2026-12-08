#!/bin/bash
# Marker calls of several flucut builds against a truth made without
# flucut: published tools on the IRMA consensus, or the genome of
# simulated samples (see README.md).
#
# Usage:
#   run.sh <output-dir> <build>=<flucut> [<build>=<flucut> ...]
#
# Environment:
#   STEPS     the steps to run (default: datasets run tools anchors score)
#   COMPARE   the builds compared, as before:after pairs (default: each
#             build against the one before it)
#   JOBS, THREADS   flucut runs at a time and threads of each (3, 4)
#   STUDIES_PYTHON  the Python of the studies (default:
#             ../.conda/studies beside the repository)
#
# Steps:
#   datasets  the sample tables of the datasets read with published
#             tools (<output>/datasets/)
#   run       every build on every sample (<output>/runs/<build>/ for the
#             consensus datasets, <output>/genome/<build>/ for the
#             simulated ones, which marker_calls_vs_genome also scores)
#   tools     published_tools_comparison on the calls of each build
#             (<output>/tools/<build>/); the tools run once, for the
#             first build, and their readings are shared
#   anchors   flucut -D of each build on the first reads of a sample: the
#             references without an anchor (<output>/results/anchors/)
#   score     <output>/results/: calls.tsv, counts.tsv, changes.tsv,
#             changes_summary.tsv, anchor_searches.tsv,
#             records_without_anchor.tsv
#   timing    the builds in turn, ROUNDS times (default 5), on the samples
#             of `timing` in the settings: <output>/results/timings.tsv and
#             timing_summary.tsv (ratios to the build TIMING_REFERENCE,
#             default the second build); not among the default steps, run
#             it alone on a quiet machine; TIMING_NAME (default timings)
#             names the tables instead: <name>.tsv, <name>_summary.tsv

set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDIES=$(dirname "$HERE")
REPO=$(dirname "$STUDIES")
PYTHON=${STUDIES_PYTHON:-$(dirname "$REPO")/.conda/studies/bin/python}
SETTINGS=$HERE/settings.yaml
JOBS=${JOBS:-3}
THREADS=${THREADS:-4}
export JOBS THREADS STUDIES_PYTHON=$PYTHON

die() { echo "run.sh: $*" >&2; exit 1; }
[ $# -ge 2 ] || { sed -n '2,/^$/p' "$0" | sed 's/^# \?//'; exit 1; }
OUT=$(realpath -m "$1")
shift
NAMES=() PROGRAMS=()
for b in "$@"; do
  [[ "$b" == *=* ]] || die "a build is <name>=<flucut>: $b"
  [ -x "${b#*=}" ] || die "no flucut program ${b#*=}"
  NAMES+=("${b%%=*}")
  PROGRAMS+=("$(realpath "${b#*=}")")
done
if [ -z "${COMPARE:-}" ]; then
  COMPARE=
  for ((i = 1; i < ${#NAMES[@]}; i++)); do
    COMPARE+="${NAMES[i-1]}:${NAMES[i]} "
  done
fi

setting() {  # setting <python expression on s, the settings>
  "$PYTHON" -c "import yaml; s = yaml.safe_load(open('$SETTINGS')); $1"
}
CONSENSUS_SETS=$(setting "print(' '.join(s['consensus_truth']))")
GENOME_SETS=$(setting "print(' '.join(s['genome_truth']))")

step_datasets() {
  "$PYTHON" "$HERE/scripts/make_datasets.py" "$SETTINGS" "$REPO/datasets" \
    "$OUT" "${NAMES[@]}"
}

step_run() {
  local i name ds
  for i in "${!NAMES[@]}"; do
    name=${NAMES[i]}
    for ds in $CONSENSUS_SETS; do
      FLUCUT=${PROGRAMS[i]} "$STUDIES/reference_set_comparison/run.sh" \
        --settings "$SETTINGS" "$OUT/datasets/$ds/dataset.yaml" \
        "$OUT/runs/$name/$ds" run
    done
    for ds in $GENOME_SETS; do
      FLUCUT=${PROGRAMS[i]} "$STUDIES/marker_calls_vs_genome/run.sh" \
        "$REPO/datasets/$ds/dataset.yaml" "$OUT/genome/$name/$ds"
    done
  done
}

# the settings of published_tools_comparison, reading the calls of <build>
tools_settings() {
  "$PYTHON" -c "
import sys, yaml
s = yaml.safe_load(open(sys.argv[1]))
s['columns']['flucut'] = 'flucut_%s_dir' % sys.argv[2]
yaml.safe_dump(s, open(sys.argv[3], 'w'), sort_keys=False)" \
    "$STUDIES/published_tools_comparison/settings.yaml" "$1" "$2"
}

step_tools() {
  local name ds first=${NAMES[0]} out k
  for name in "${NAMES[@]}"; do
    tools_settings "$name" "$OUT/datasets/published_tools_$name.yaml"
    for ds in $CONSENSUS_SETS; do
      out=$OUT/tools/$name/$ds
      if [ "$name" = "$first" ]; then
        "$STUDIES/published_tools_comparison/run.sh" --settings \
          "$OUT/datasets/published_tools_$name.yaml" \
          "$OUT/datasets/$ds/dataset.yaml" "$out"
      else
        "$STUDIES/published_tools_comparison/run.sh" --settings \
          "$OUT/datasets/published_tools_$name.yaml" \
          "$OUT/datasets/$ds/dataset.yaml" "$out" inputs
        for k in flumut nextclade cleavage; do
          ln -sfn "$OUT/tools/$first/$ds/work/$k" "$out/work/$k"
        done
        "$STUDIES/published_tools_comparison/run.sh" --settings \
          "$OUT/datasets/published_tools_$name.yaml" \
          "$OUT/datasets/$ds/dataset.yaml" "$out" markers truncation cleavage
      fi
    done
  done
}

step_anchors() {
  local i builds=() reads
  reads=$(setting "print(s['anchors_reads'])")
  for i in "${!NAMES[@]}"; do builds+=("${NAMES[i]}=${PROGRAMS[i]}"); done
  "$HERE/scripts/list_anchors.sh" "$(dirname "$REPO")/$reads" \
    "$OUT/results/anchors" "${builds[@]}"
}

step_score() {
  mkdir -p "$OUT/results"
  # shellcheck disable=SC2086
  "$PYTHON" "$HERE/scripts/score_calls.py" "$SETTINGS" "$OUT" \
    "${NAMES[@]}" > "$OUT/results/calls.tsv"
  "$PYTHON" "$HERE/scripts/compare_builds.py" "$OUT/results/calls.tsv" \
    "$OUT/results" $COMPARE
  "$PYTHON" "$HERE/scripts/anchor_searches.py" "$OUT" "${NAMES[@]}" \
    > "$OUT/results/anchor_searches.tsv"
  "$PYTHON" "$HERE/scripts/records_without_anchor.py" "$OUT" \
    "$OUT/results/calls.tsv" "${NAMES[@]}" \
    > "$OUT/results/records_without_anchor.tsv"
}

step_timing() {
  local name=${TIMING_NAME:-timings} i builds=()
  local table=$OUT/results/$name.tsv summary=$OUT/results/${name}_summary.tsv
  [ "$name" != timings ] || summary=$OUT/results/timing_summary.tsv
  mkdir -p "$OUT/results"
  "$PYTHON" "$HERE/scripts/timing_inputs.py" "$SETTINGS" "$REPO/datasets" \
    > "$OUT/results/timing_inputs.tsv"
  for i in "${!NAMES[@]}"; do builds+=("${NAMES[i]}=${PROGRAMS[i]}"); done
  DATA_ROOT=$(dirname "$REPO") "$HERE/scripts/time_builds.sh" \
    "$OUT/results/timing_inputs.tsv" "${ROUNDS:-5}" "$table" "${builds[@]}"
  "$PYTHON" "$HERE/scripts/timing_summary.py" "$table" \
    "${TIMING_REFERENCE:-${NAMES[1]:-${NAMES[0]}}}" \
    > "$summary"
}

for s in ${STEPS:-datasets run tools anchors score}; do
  declare -F "step_$s" > /dev/null || die "no step $s"
  echo "== marker_fallback_measure: $s" >&2
  "step_$s"
done
