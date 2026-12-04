#!/bin/bash
# Deposited consensus scan: screen the records of a query for the residue at
# an anchored motif, follow the records that carry the variant to their
# reads, and measure runs at the site (see README.md).
#
# Usage: run.sh <config> <output-dir> [step ...]
#
#   fetch    the records of QUERY, the query and the date      (query.tsv)
#   screen   six-frame screen of the motif, positive control
#            (screen.tsv, tally.tsv)
#   link     BioProject, BioSample, technology, Entrez links   (links.tsv)
#   runs     runs deposited under those projects and samples
#            (runs.tsv, record_runs.tsv)
#   measure  the runs of MEASURE_TABLE mapped at the site
#            (measured_runs.tsv, measured/)
#   report   report.md from the tables above
#
# With no step, all are run in that order. Each step reads the tables of the
# steps before it from <output-dir>, so one can be repeated alone. Records
# and reads are downloaded into <output-dir>/work and removed after use;
# what was removed is listed in removed_downloads.tsv.

set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
config=$(realpath "$1"); out=$2; shift 2
steps=("$@")
[ ${#steps[@]} -gt 0 ] || steps=(fetch screen link runs measure report)
source "$config"
[ -n "${SCAN_ENV:-}" ] && PATH=$SCAN_ENV/bin:$PATH
mkdir -p "$out/work"; out=$(realpath "$out"); work=$out/work
py=python3; S=$here/scripts
cd "$here"   # config paths are relative to the study directory

removed() {
  printf '%s\t%s\t%s\n' "$1" "$2" "$3" >> "$out/removed_downloads.tsv"
}

step_fetch() {
  if [ -n "$SCREEN_FROM" ]; then
    cp "$SCREEN_FROM/query.tsv" "$out/query.tsv"; return
  fi
  $py "$S/fetch_records.py" "$QUERY" "$work/records.fasta" "$out/query.tsv"
}

step_screen() {
  if [ -n "$SCREEN_FROM" ]; then
    cp "$SCREEN_FROM/screen.tsv" "$SCREEN_FROM/tally.tsv" "$out/"; return
  fi
  $py "$S/screen_motif.py" "$work/records.fasta" "$MOTIF" "$GROUP" "$VARIANT" \
      "$CONTROL" "$out/screen.tsv" "$out/tally.tsv"
  # keep the records that are not wild type; the tally holds the counts
  awk -F'\t' -v w="$WILDTYPE" 'NR==1 || $2!=w' "$out/screen.tsv" \
    > "$out/screen.tmp" \
    && mv "$out/screen.tmp" "$out/screen.tsv"
  removed records.fasta "$(stat -c %s "$work/records.fasta")" \
    "records of query.tsv, screened"
  rm -f "$work/records.fasta"
}

step_link() {
  awk -F'\t' -v v="$VARIANT" 'NR>1 && $2==v {print $1}' "$out/screen.tsv" \
    > "$out/variant_records.txt"
  $py "$S/link_records.py" "$out/variant_records.txt" "$out/links.tsv"
}

step_runs() {
  $py "$S/project_runs.py" "$out/links.tsv" "$out/runs.tsv" \
    "$out/record_runs.tsv" ${EXTRA_PROJECTS:-}
}

step_measure() {
  local f="$out/measured_runs.tsv" d="$out/measured"; mkdir -p "$d"
  : > "$f"
  tail -n +2 "$here/$MEASURE_TABLE" \
    | while IFS=$'\t' read -r run rec plat maxr group; do
    [ -z "$PLATFORM" ] || [ "$plat" = "$PLATFORM" ] || continue
    local preset=sr; [ "$plat" = OXFORD_NANOPORE ] && preset=map-ont
    local ref="$work/$rec.fa"
    [ -s "$ref" ] || $py "$S/fetch_reads.py" --record "$rec" > "$ref"
    local strand=$(awk -F'\t' -v a="$rec" '$1==a {print substr($3,1,1)}' \
      "$out/screen.tsv")
    local codon=$(awk -F'\t' -v a="$rec" '$1==a {print $4}' "$out/screen.tsv")
    [ "$strand" = "+" ] \
      || { echo "skip $run: $rec not on + strand" >&2; continue; }
    [ -s "$d/$run.summary.tsv" ] || {
      mkdir -p "$work/$run"
      mapfile -t fq < <($py "$S/fetch_reads.py" "$run" "$maxr" "$work/$run")
      $py "$S/measure_run.py" "$run" "$ref" "$codon" "$preset" \
          "$SITE_OFFSET" "$WINDOW" \
          "$d/$run" "${fq[@]}"
      removed "$run" "$(cat "${fq[@]}" | wc -c)" \
        "first $maxr reads per file, mapped to $rec"
      rm -rf "$work/$run"
    }
    printf '%s\t%s\t%s\t%s\n' "$run" "$rec" "$plat" "$group" >> "$f"
  done
}

step_report() {
  $py "$S/report.py" "$config" "$out"
}

mkdir -p "$out"
for s in "${steps[@]}"; do echo "== $s" >&2; "step_$s"; done
rm -rf "$work/"*.fa 2>/dev/null || true; rmdir "$work" 2>/dev/null || true
