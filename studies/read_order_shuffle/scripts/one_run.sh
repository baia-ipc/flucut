#!/bin/bash
# One flucut run of the read order study: the reads of one sample in one
# order (arm). Called by run.sh, here or on another machine of the shared
# disk.
#
# Usage: one_run.sh <sample> <arm> <reads_1>
#
# The arm is "order" (the file as it is), "first" (its first reads
# only) or "seed<k>" (all its reads in the random order of seed k).
#
# From the environment: OUT, FLUCUT, PYTHON, THREADS, FIRST_READS and
# OPTIONS (flucut options added to the command).
# The summary and log are kept in $OUT/work/flucut/<sample>/<arm>/; a run
# already done is not done again.

set -euo pipefail
export LC_ALL=C
sample=$1 arm=$2 reads=$3
here=$(cd "$(dirname "$0")" && pwd)
dest=$OUT/work/flucut/$sample/$arm
[ -s "$dest/flucut_summary.json" ] && exit 0
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
case $arm in
  order) input=$reads ;;
  first) input=$tmp/first.fastq.gz
         "$PYTHON" "$here/shuffle_reads.py" --first "$FIRST_READS" \
           "$reads" "$input" ;;
  seed*) input=$tmp/shuffled.fastq.gz
         "$PYTHON" "$here/shuffle_reads.py" "$reads" "$input" "${arm#seed}" ;;
  *) echo "no arm $arm" >&2; exit 1 ;;
esac
rm -rf "$dest"
mkdir -p "$dest"
# shellcheck disable=SC2086
"$FLUCUT" -q -j "$THREADS" -o "$dest" -L "$dest.log" ${OPTIONS:-} "$input"
# only the summary is read: the trimmed reads are not kept
find "$dest" -name '*.fastq.gz' -delete
echo "$sample $arm"
