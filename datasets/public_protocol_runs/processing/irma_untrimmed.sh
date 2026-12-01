#!/bin/bash
# IRMA on the reads as they were downloaded, with no trimming. This arm
# does not involve flucut at all: it is what the consensus looks like
# before the primers are removed, and the comparison the trimmed arm is
# made against.
#   public_runs/<run>/irma_untrimmed/
#
# Usage: irma_untrimmed.sh <manifest.tsv>
# The manifest is the one of the download: run, platform, project, arm,
# sample. Runs that already have an HA assembly are left alone.
set -uo pipefail
MANIFEST=${1:?manifest.tsv}
BASE=/home/baia/prj/flucut/processed
. "$BASE/env.sh"
export NSLOTS=${NSLOTS:-4}
JOBS=${IRMA_JOBS:-4}

while IFS=$'\t' read -r run plat proj arm sample; do
  [ "$run" = run ] && continue
  [ -z "$run" ] && continue
  mkdir -p "$BASE/public_runs/$run"
  out=$BASE/public_runs/$run/irma_untrimmed
  if ls "$out/"*HA*.fasta >/dev/null 2>&1; then echo "skip $run (done)"; continue; fi
  rm -rf "${out:?}"
  log=$BASE/public_runs/$run/irma_untrimmed.log
  if [ "$plat" = nanopore ]; then
    "$IRMA" FLU-minion "$BASE/reads/$run/$run.fastq.gz" "$out" > "$log" 2>&1 &
  else
    "$IRMA" FLU "$BASE/reads/$run/${run}_1.fastq.gz" \
                "$BASE/reads/$run/${run}_2.fastq.gz" "$out" > "$log" 2>&1 &
  fi
  echo "irma start $run $plat $arm"
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
done < "$MANIFEST"
wait
echo "all untrimmed IRMA runs finished"
