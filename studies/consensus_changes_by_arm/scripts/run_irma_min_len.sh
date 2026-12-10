#!/usr/bin/env bash
# Assemble the reads of the deletions-only arm again with IRMA at another
# minimum read length (MIN_LEN, in bases), for a few samples.
#
# Usage:
#   run_irma_min_len.sh <processed_dir> <irma> <min_len> <sample>...
# <processed_dir> holds flucut-deletions-only/raw/inhouse_nanopore/ (the cut
# reads) and the IRMA arms; <irma> is the IRMA executable; a sample is
# <run>/<barcode>, e.g. 20250709_Influenza_Run_26_R10/barcode02.
# Writes <processed_dir>/IRMA/flucut-deletions-only-min-len-<min_len>/
# inhouse_nanopore/<run>/<barcode>/ (the IRMA project) with its log and
# timing; a sample that has its project is skipped. The other IRMA settings
# are those of the module FLU-minion.
set -euo pipefail
[ $# -ge 4 ] || { sed -n '2,/^set /p' "$0" | sed 's/^# \{0,1\}//' >&2; exit 1; }
processed=$(realpath "$1"); irma=$2; min_len=$3; shift 3
arm=$processed/IRMA/flucut-deletions-only-min-len-$min_len
mkdir -p "$arm"
cat > "$arm/irma_config.sh" <<CONFIG
# IRMA settings of this arm (--external-config): the module FLU-minion with
# a minimum read length of $min_len bases instead of 150
TMP=/dev/shm
MIN_LEN=$min_len
CONFIG
for sample in "$@"; do
  run=${sample%/*}; barcode=${sample#*/}
  dir=$arm/inhouse_nanopore/$run
  [ -d "$dir/$barcode" ] && continue
  reads=$processed/flucut-deletions-only/raw/inhouse_nanopore/$run/$barcode
  reads=$reads/${run}_$barcode.fastq.gz
  mkdir -p "$dir"
  (cd "$dir" && /usr/bin/time -v -o "$barcode.time.log" \
     "$irma" FLU-minion "$reads" "$barcode" \
     --external-config "$arm/irma_config.sh" \
     > "$barcode.irma.log" 2>&1)
done
