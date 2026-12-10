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

# the columns this needs, in a fixed order. An empty value is printed as
# "-": read(1) treats a tab as whitespace and would collapse two of them,
# which would shift every later field of a run without a second read file.
fields() {
  awk -F'\t' -v OFS='\t' -v want="$1" '
    NR == 1 { n = split(want, w, ",")
              for (i = 1; i <= NF; i++) c[$i] = i; next }
    { for (i = 1; i <= n; i++) {
        v = $(c[w[i]]); if (v == "") v = "-"
        printf "%s%s", v, (i < n ? OFS : ORS) } }' "$SHEET"
}
undash() { [ "$1" = "-" ] && echo "" || echo "$1"; }

# a column the script needs must be in the sheet: without it awk reads a
# whole row in its place and every later field of the row shifts
check_columns() {
  awk -F'\t' -v want="$1" '
    NR == 1 { n = split(want, w, ",")
              for (i = 1; i <= NF; i++) h[$i] = 1
              for (i = 1; i <= n; i++) if (!(w[i] in h)) m = m " " w[i]
              if (m != "") {
                print "the sheet lacks the column(s)" m > "/dev/stderr"
                exit 1 }
              exit 0 }' "$SHEET"
}
check_columns sample,platform,reads_1,reads_2,irma_untrimmed_dir || exit 1

# IRMA moves its finished project into place at the end. The move is made
# from the directory it is given the output name in, so the output is
# named there and the read files are given absolutely; a relative output
# path would be resolved against IRMA's own working directory.
run_irma() {
  local module=$1 out=$2 log=$3 reads1=$4 reads2=${5:-}
  local where name
  where=$(cd "$(dirname "$out")" && pwd); name=$(basename "$out")
  reads1=$(readlink -f "$reads1")
  [ -n "$reads2" ] && reads2=$(readlink -f "$reads2")
  ( cd "$where" && "$IRMA" "$module" "$reads1" $reads2 "$name" ) > "$log" 2>&1
}

while IFS=$'\t' read -r run plat r1 r2 out; do
  r2=$(undash "$r2"); out=$(undash "$out")
  [ -n "$out" ] || { echo "no irma_untrimmed_dir  $run"; continue; }
  # IRMA has run when it left its tables, or, where it assembled
  # nothing, its read report; a finished run may have no HA
  if [ -d "$out/tables" ] || [ -f "$out/read_QC_filtering.txt" ]; then
    echo "skip       $run (already assembled)"; continue
  fi
  mkdir -p "$(dirname "$out")"
  log="$(dirname "$out")/$(basename "$out").irma_untrimmed.log"
  if [ "$plat" = nanopore ]; then
    run_irma FLU-minion "$out" "$log" "$r1" &
  else
    run_irma FLU "$out" "$log" "$r1" "$r2" &
  fi
  echo "irma start $run  $plat"
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
done < <(fields sample,platform,reads_1,reads_2,irma_untrimmed_dir)
wait
echo "all untrimmed IRMA runs finished"
