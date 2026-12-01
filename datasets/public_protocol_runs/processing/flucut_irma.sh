#!/bin/bash
# flucut in its default configuration on each downloaded run, then IRMA on
# the trimmed reads. The untrimmed IRMA of each run is already in
# public_runs/<run>/irma_untrimmed and is not repeated.
#   public_runs/<run>/flucut/        flucut output, trimmed reads included
#   public_runs/<run>/irma_flucut/   IRMA on the trimmed reads
set -uo pipefail

MANIFEST=${1:?manifest.tsv}
BASE=/home/baia/prj/flucut/processed
. "$BASE/env.sh"
# A copy of the binary, not the one in code/bin: that tree is built by
# other sessions while this runs, which makes the executable vanish for
# the moment of the link and would otherwise let different runs use
# different builds. The commit it was taken from is beside it.
FLUCUT=$BASE/public_runs/bin/flucut
export NSLOTS=${NSLOTS:-4}
JOBS=${IRMA_JOBS:-4}
R=$BASE/reads
P=$BASE/public_runs

while IFS=$'\t' read -r run plat proj arm sample; do
  [ "$run" = run ] && continue
  [ -z "$run" ] && continue
  out=$P/$run
  mkdir -p "$out"

  # 1. flucut, default configuration
  if [ ! -s "$out/flucut/flucut_summary.json" ]; then
    rm -rf "$out/flucut"
    if [ "$plat" = nanopore ]; then
      "$FLUCUT" -o "$out/flucut" "$R/$run/$run.fastq.gz" \
        > "$out/flucut.log" 2>&1
    else
      # flucut does not infer the platform from the input: without -p an
      # Illumina run is trimmed with the nanopore window and reports no
      # cleavage site.
      "$FLUCUT" -p illumina -o "$out/flucut" "$R/$run/${run}_1.fastq.gz" "$R/$run/${run}_2.fastq.gz" \
        > "$out/flucut.log" 2>&1
    fi
    [ -s "$out/flucut/flucut_summary.json" ] || { echo "FLUCUT FAIL $run"; continue; }
    echo "flucut ok  $run  $plat  $arm"
  fi

  # 2. IRMA on the trimmed reads
  if ls "$out/irma_flucut/"*HA*.fasta >/dev/null 2>&1; then
    echo "skip irma  $run (done)"; continue
  fi
  rm -rf "$out/irma_flucut"
  if [ "$plat" = nanopore ]; then
    t="$out/flucut/$run.fastq.gz"
    [ -s "$t" ] || { echo "NO TRIMMED READS $run"; continue; }
    "$IRMA" FLU-minion "$t" "$out/irma_flucut" > "$out/irma_flucut.log" 2>&1 &
  else
    t1="$out/flucut/${run}_1.fastq.gz"; t2="$out/flucut/${run}_2.fastq.gz"
    [ -s "$t1" ] && [ -s "$t2" ] || { echo "NO TRIMMED READS $run"; continue; }
    "$IRMA" FLU "$t1" "$t2" "$out/irma_flucut" > "$out/irma_flucut.log" 2>&1 &
  fi
  echo "irma start $run  $plat  $arm"
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
done < "$MANIFEST"
wait
echo "all flucut and IRMA runs finished"
