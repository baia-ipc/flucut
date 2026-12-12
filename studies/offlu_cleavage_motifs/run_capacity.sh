#!/bin/bash
# How long a cleavage site flucut reads whole, and how well: reads are
# simulated from genomes whose haemagglutinin carries each motif of the
# OFFLU list, and from genomes with the low pathogenic H5 site lengthened
# by 0 to 16 residues; flucut reads the site from them, and what it
# reads is put beside what the genome carries (see README.md).
#
# Usage:
#   run_capacity.sh <genome.fasta> <output-dir>
#
# The genome is a complete genome of influenza A (the one of the
# simulated sets, references/simulated_error_rates/genomes/genome.fasta).
# Every motif is simulated at the error rates of ERRORS (default
# "0.04 0.08"), READS reads per segment (default 600), and the output
# directory holds genomes/, reads/<error>/<id>/, sites/<error>/<id>.json
# and results/capacity.tsv. A run already done is not done again.
#
# The flucut program is bin/flucut of the repository, or FLUCUT.

set -euo pipefail
export LC_ALL=C
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
GENOME=$(realpath "$1")
OUT=$(mkdir -p "$2" && cd "$2" && pwd)
export FLUCUT=${FLUCUT:-$REPO/bin/flucut}
PYTHON=${STUDIES_PYTHON:-$REPO/../.conda/studies/bin/python}
ERRORS=${ERRORS:-"0.04 0.08"}
READS=${READS:-600}
JOBS=${JOBS:-4}
export HERE REPO OUT PYTHON READS
export PYTHONPATH=$HERE/scripts:$REPO/studies/lib
PYTHONPATH=$PYTHONPATH:$REPO/eval-tools/read-simulation

[ -x "$FLUCUT" ] || { echo "no flucut at $FLUCUT" >&2; exit 1; }

# one genome at one error rate: simulate, read the site, keep the site
one() {
  local error=$1 id=$2
  local site=$OUT/sites/$error/$id.json
  [ -s "$site" ] && return 0
  local sim=$OUT/reads/$error/$id work=$OUT/work/$error/$id
  mkdir -p "$(dirname "$site")"
  rm -rf "$sim" "$work"
  "$PYTHON" "$REPO/eval-tools/read-simulation/read-simulation" simulate \
    "$OUT/genomes/$id/genome.fasta" "$sim" --error-rate "$error" \
    --reads-per-segment "$READS" --internal-share 0 --seed 1 > /dev/null
  mkdir -p "$work"
  "$FLUCUT" -q -j 1 -o "$work" -L "$work.log" "$sim/reads.fastq.gz"
  "$PYTHON" "$REPO/studies/cleavage_site_verdicts/scripts/site_json.py" \
    "$work/flucut_summary.json" "$site"
  rm -rf "$sim" "$work"
  echo "$error $id"
}
export -f one

if [ ! -s "$OUT/genomes/truth.tsv" ]; then
  "$PYTHON" "$HERE/scripts/make_site_genomes.py" \
    "$REPO/metadata/cleavage_motifs.yaml" "$GENOME" "$OUT/genomes"
fi
for error in $ERRORS; do
  tail -n +2 "$OUT/genomes/truth.tsv" | cut -f1 |
    sed "s/^/$error /"
done | xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _
"$PYTHON" "$HERE/scripts/score_capacity.py" "$OUT"
