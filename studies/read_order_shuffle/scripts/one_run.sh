#!/bin/bash
# One flucut run of the read order study: the first reads of a sample in
# one order (arm). Called by run.sh, here or on another machine of the
# shared disk.
#
# Usage: one_run.sh <sample> <arm> <reads>
#
# The arm is "order" (the first reads of the files as they are) or
# "seed<k>" (the first reads after all the reads were put in the random
# order of seed k). <reads> is a FASTQ file or a folder of them.
#
# From the environment: OUT, FLUCUT, PYTHON, THREADS, RUN_READS (the
# reads given to flucut) and OPTIONS (flucut options added to the command).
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
  order|seed*) how=${arm#seed}; [ "$arm" != order ] || how=order ;;
  *) echo "no arm $arm" >&2; exit 1 ;;
esac
"$PYTHON" "$here/shuffle_reads.py" "$reads" "$tmp/reads.fastq.gz" "$how" \
  "$RUN_READS"
rm -rf "$dest"
mkdir -p "$dest"
# shellcheck disable=SC2086
"$FLUCUT" -q -j "$THREADS" -o "$dest" -L "$dest.log" ${OPTIONS:-} \
  "$tmp/reads.fastq.gz"
# only the summary is read: the trimmed reads are not kept
find "$dest" -name '*.fastq.gz' -delete
echo "$sample $arm"
