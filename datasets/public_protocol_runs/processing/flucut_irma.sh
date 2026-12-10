#!/bin/bash
# flucut in its default configuration on each downloaded run, then IRMA
# on the trimmed reads. The untrimmed IRMA of each run is made by
# irma_untrimmed.sh and is not repeated here.
#
# Reads the dataset's samples.tsv: each run's reads (reads_1, reads_2)
# and where its outputs belong (flucut_dir, irma_dir). A step already
# done is not repeated, so this can be run again after new runs are
# added, and two sheets naming the same run give the same directories
# and do the work once.
#
#   flucut_irma.sh [<samples.tsv>]
#
# Run it from the root of the data tree (the paths of the sheet are
# written from there). The programs come from $FLUCUT and $IRMA.
set -uo pipefail

SHEET=${1:-code/datasets/public_protocol_runs/samples.tsv}
FLUCUT=${FLUCUT:?set FLUCUT to the flucut executable}
IRMA=${IRMA:?set IRMA to the IRMA executable}
export NSLOTS=${NSLOTS:-4}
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
check_columns sample,platform,reads_1,reads_2,flucut_dir,irma_dir || exit 1

while IFS=$'\t' read -r run plat r1 r2 out irma_out; do
  r2=$(undash "$r2"); out=$(undash "$out"); irma_out=$(undash "$irma_out")
  { [ -n "$out" ] && [ -n "$irma_out" ]; } ||
    { echo "no flucut_dir or irma_dir  $run"; continue; }

  # 1. flucut, default configuration
  if [ ! -s "$out/flucut_summary.json" ]; then
    mkdir -p "$(dirname "$out")"
    # flucut does not infer the platform from the input: without -p an
    # Illumina run is trimmed with the nanopore window and reports no
    # cleavage site.
    if [ "$plat" = nanopore ]; then
      "$FLUCUT" -o "$out" "$r1" > "$out.flucut.log" 2>&1
    else
      "$FLUCUT" -p illumina -o "$out" "$r1" "$r2" > "$out.flucut.log" 2>&1
    fi
    [ -s "$out/flucut_summary.json" ] || { echo "FLUCUT FAIL $run"; continue; }
    echo "flucut ok  $run  $plat"
  fi

  # 2. IRMA on the trimmed reads
  # IRMA has run when it left its tables, or, where it assembled
  # nothing, its read report; a finished run may have no HA
  if [ -d "$irma_out/tables" ] || [ -f "$irma_out/read_QC_filtering.txt" ]; then
    echo "skip irma  $run (already assembled)"; continue
  fi
  mkdir -p "$(dirname "$irma_out")"
  log="$(dirname "$irma_out")/$(basename "$irma_out").irma_flucut.log"
  if [ "$plat" = nanopore ]; then
    t="$out/$(basename "$r1")"
    [ -s "$t" ] || { echo "NO TRIMMED READS $run"; continue; }
    "$IRMA" FLU-minion "$t" "$irma_out" > "$log" 2>&1 &
  else
    t1="$out/${run}_1.fastq.gz"; t2="$out/${run}_2.fastq.gz"
    [ -s "$t1" ] && [ -s "$t2" ] || { echo "NO TRIMMED READS $run"; continue; }
    "$IRMA" FLU "$t1" "$t2" "$irma_out" > "$log" 2>&1 &
  fi
  echo "irma start $run  $plat"
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
done < <(fields sample,platform,reads_1,reads_2,flucut_dir,irma_dir)
wait
echo "all flucut and IRMA runs finished"
