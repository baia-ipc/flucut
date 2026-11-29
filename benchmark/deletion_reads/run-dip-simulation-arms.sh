#!/bin/bash
# The arms of the DI simulation (the study dip_simulation: flucut, IRMA on
# arms A to D, the correction E, the scores) for some of its samples,
# with another flucut, into a folder of their own. The reads and the
# truth of the study are used as they are (linked); its scripts are run
# unchanged, from a copy of its layout in which the settings name the
# flucut given.
#
# Usage: run-dip-simulation-arms.sh <flucut> <label> <study> <outdir>
#            <jobs> <sample>...
#
# <study>: the dip_simulation folder. <label>: what the flucut is (a
# commit), written into the settings. Output, in <outdir>: config/,
# results/samples.tsv (the samples given), results/samples/<sample>/ (as
# in the study), results/scores.tsv, positions.tsv, summary.tsv.
set -euo pipefail
flucut=$(realpath "$1") label=$2 study=$(realpath "$3") out=$4 jobs=$5
shift 5
mkdir -p "$out/config" "$out/results/samples" "$out/results/logs" "$out/work"
out=$(realpath "$out")
sed -e "s#^FLUCUT_COMMIT=.*#FLUCUT_COMMIT=$label#" \
    -e "s#^FLUCUT=.*#FLUCUT=$flucut#" \
    "$study/config/settings.sh" > "$out/config/settings.sh"
ln -sfn "$study/results/genomes" "$out/results/genomes"
{ head -1 "$study/results/samples.tsv"
  for s in "$@"; do
    awk -F'\t' -v s="$s" '$1 == s' "$study/results/samples.tsv"
  done; } > "$out/results/samples.tsv"
for s in "$@"; do
  mkdir -p "$out/results/samples/$s"
  for f in reads.fastq.gz truth.tsv.gz; do
    ln -sfn "$study/results/samples/$s/$f" "$out/results/samples/$s/$f"
  done
done
cd "$out"
source config/settings.sh
export study
printf '%s\n' "$@" | xargs -P "$jobs" -I{} bash -c \
  'nice -n 19 "$study/scripts/run_sample.sh" {}' > results/logs/run.log 2>&1
$PY "$study/scripts/correct_samples.py" "$jobs"
$PY "$study/scripts/score.py" "$jobs"
