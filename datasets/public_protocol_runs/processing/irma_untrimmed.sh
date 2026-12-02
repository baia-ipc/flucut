#!/bin/bash
# IRMA on the reads as downloaded, which does not depend on flucut.
#
# Reads the dataset's samples.tsv: each run's reads (reads_1, reads_2)
# and where its assembly belongs (irma_untrimmed_dir). A run whose
# assembly is already there is not repeated, so this can be run again
# after new runs are added.
#
#   irma_untrimmed.sh [<samples.tsv>]
#
# Run it from the root of the data tree (the paths of the sheet are
# written from there). IRMA comes from $IRMA, or from the dataset.
set -uo pipefail

SHEET=${1:-code/datasets/public_protocol_runs/samples.tsv}
IRMA=${IRMA:?set IRMA to the IRMA executable}
JOBS=${IRMA_JOBS:-4}

col() { head -1 "$SHEET" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1; }
c_plat=$(col platform); c_r1=$(col reads_1); c_r2=$(col reads_2)
c_out=$(col irma_untrimmed_dir); c_sample=$(col sample)

tail -n +2 "$SHEET" | while IFS=$'\t' read -r -a f; do
  run=${f[$((c_sample-1))]}; plat=${f[$((c_plat-1))]}
  r1=${f[$((c_r1-1))]}; r2=${f[$((c_r2-1))]:-}
  out=${f[$((c_out-1))]}
  [ -n "$out" ] || { echo "no irma_untrimmed_dir  $run"; continue; }
  # IRMA has run when it left its tables, or, where it assembled
  # nothing, its read report; a finished run may have no HA
  if [ -d "$out/tables" ] || [ -f "$out/read_QC_filtering.txt" ]; then
    echo "skip       $run (already assembled)"; continue
  fi
  mkdir -p "$(dirname "$out")"
  log="$(dirname "$out")/$(basename "$out").irma_untrimmed.log"
  if [ "$plat" = nanopore ]; then
    "$IRMA" FLU-minion "$r1" "$out" > "$log" 2>&1 &
  else
    "$IRMA" FLU "$r1" "$r2" "$out" > "$log" 2>&1 &
  fi
  echo "irma start $run  $plat"
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
done
wait
echo "all untrimmed IRMA runs finished"
