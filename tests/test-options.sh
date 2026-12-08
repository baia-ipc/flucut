#!/bin/bash
#
# Validation of the command line of flucut: each invalid command line
# must be rejected with exit status 1 (the Makefile gives valgrind
# another exit status for its own errors); the help and the version must
# succeed.
#
# Usage: tests/test-options.sh <flucut> "<valgrind command or empty>"
#

set -uo pipefail
prog=$1
valgrind=${2:-}
outdir=$(mktemp -d "${TMPDIR:-/tmp}/flucut-options-XXXXXX")
trap 'rm -rf "$outdir"' EXIT
reads=testdata/reads.fastq
refs=testdata/ref-ha.fasta
failed=0

# run flucut with the arguments after the first; the first is the exit
# status expected
expect() {
  local expected=$1
  shift
  local status=0
  # shellcheck disable=SC2086
  $valgrind "$prog" -o "$outdir/out" "$@" > /dev/null 2>&1 || status=$?
  if [ "$status" -ne "$expected" ]; then
    echo "[FAIL] options test: flucut $* (exit status $status," \
      "expected $expected)"
    failed=1
  fi
}

expect 0 -h
expect 0 -V
# no input
expect 1
# keeping the termini needs the references
expect 1 -s no-such-scheme "$reads"
# schemes joined by +, and the scheme chosen from the reads
expect 0 -s opti+ibv-ga2 -r off "$reads"
expect 1 -s opti+ "$reads"
expect 1 -s opti+nothing "$reads"
expect 0 -s auto -r off "$reads"
expect 0 -s AUTO --virus b -r off "$reads"
expect 1 -e -1 "$reads"
expect 1 -e 1.5 "$reads"
expect 1 -e x "$reads"
expect 1 -e autox "$reads"
# a percentage of the primer length: from 0% to below 100%
expect 0 -e 20% -r off "$reads"
expect 1 -e 100% "$reads"
expect 1 -e -5% "$reads"
expect 1 -e x% "$reads"
expect 1 -e % "$reads"
expect 1 -e 20%% "$reads"
expect 1 -w -1 "$reads"
expect 1 -m 0 "$reads"
expect 1 -j 0 "$reads"
expect 1 -p pacbio "$reads"
# --no-platform-check needs a platform given (not -p auto)
expect 1 --no-platform-check "$reads"
expect 1 -p auto --no-platform-check "$reads"
expect 1 --adapters nb,xx "$reads"
# live mode: its options require it, its inputs must be directories
expect 1 --timeout 5m testdata/fastq_pass
expect 1 --min-age 5 testdata/fastq_pass
expect 1 --scan-interval 1 testdata/fastq_pass
expect 1 --live "$reads"
expect 1 --live --timeout 0 testdata/fastq_pass
expect 1 --live --timeout x testdata/fastq_pass
expect 1 --live --scan-interval 0 testdata/fastq_pass
expect 1 --adapters "" "$reads"
expect 1 -j 1000 "$reads"
expect 1 --compress-level 0 "$reads"
expect 1 --compress-level 13 "$reads"
expect 1 --compress-level x "$reads"
expect 1 --probe-len 10 -r "$refs" "$reads"
expect 1 --probe-errors 1 -r "$refs" "$reads"
expect 0 --probe-errors 20% -r "$refs" "$reads"
expect 1 --probe-errors 100% -r "$refs" "$reads"
expect 1 --terminal-window -5 -r "$refs" "$reads"
# the segment shown in the report: a number (1-8) or a gene; it needs
# the references
expect 1 --report-segment 9 -r "$refs" "$reads"
expect 1 --report-segment XX -r "$refs" "$reads"
expect 1 --report-segment HA -r off "$reads"
expect 0 --report-segment HA -r "$refs" "$reads"
expect 0 --report-segment 6 -r "$refs" "$reads"
# the segment of the classification: as above; the report shows the same
# segment
expect 1 --segment 0 -r "$refs" "$reads"
expect 1 --segment XX -r "$refs" "$reads"
expect 1 --segment HA -r off "$reads"
expect 1 --segment HA --report-segment NA -r "$refs" "$reads"
expect 0 --segment HA -r "$refs" "$reads"
expect 0 --segment 4 --report-segment HA -r "$refs" "$reads"
# a file for each category of reads: it needs the references
expect 1 --by-category -r off "$reads"
expect 0 --by-category -r "$refs" "$reads"
# what is written of the kinds of reads: keep, cut or filter (cut only
# for the reads with several amplicons and those with a deletion), and
# for the unplaced reads keep, filter, filter-amplicon or
# filter-fragment; the deletions and the unplaced reads need the
# references, but for keep (and the default of --deletions, which falls
# back to keep)
expect 1 --chimeras drop "$reads"
expect 0 --chimeras keep -r off "$reads"
expect 0 --chimeras filter -r off "$reads"
expect 1 --deletions none -r "$refs" "$reads"
expect 1 --deletions cut -r off "$reads"
expect 1 --deletions filter -r off "$reads"
expect 0 --deletions keep -r off "$reads"
# what is kept of the primers: remove or keep; keep needs the references
expect 0 --internal-primers remove --tails remove -r off "$reads"
expect 0 --internal-primers keep --tails keep -r "$refs" "$reads"
expect 1 --internal-primers none -r "$refs" "$reads"
expect 1 --tails none -r "$refs" "$reads"
expect 1 --internal-primers keep -r off "$reads"
expect 1 --tails keep -r off "$reads"
expect 0 -r off "$reads"
expect 0 --deletions filter -r "$refs" "$reads"
expect 1 --unplaced cut -r "$refs" "$reads"
expect 1 --unplaced fragment -r "$refs" "$reads"
expect 1 --unplaced filter -r off "$reads"
expect 1 --unplaced filter-fragment -r off "$reads"
expect 0 --unplaced keep -r off "$reads"
expect 0 --unplaced filter -r "$refs" "$reads"
expect 0 --unplaced filter-amplicon -r "$refs" "$reads"
expect 0 --unplaced filter-fragment -r "$refs" "$reads"
expect 1 --unknown filter -r "$refs" "$reads"
expect 1 --no-such-option "$reads"
# inputs: missing, not a file of reads, two with the same output
expect 1 testdata/no-such-file.fastq
expect 1 testdata/cases.tsv
expect 1 "$reads" "$reads"
# two groups with the same name (barcode01)
expect 1 testdata/barcode01 testdata/fastq_pass
# references: missing, not FASTA
expect 1 -r testdata/no-such-file.fasta "$reads"
expect 1 -r "$reads" "$reads"
expect 1 -o "" "$reads"

if [ "$failed" -eq 0 ]; then
  echo "[OK] options tests"
fi
exit "$failed"
