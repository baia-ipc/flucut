#!/bin/bash
# Download the reads of the H7 runs of this dataset and the deposited
# haemagglutinin of each, into:
#
#   reads/<run>/<run>.fastq.gz
#   deposited_ha/<accession>.fasta
#
# Files that are already present and intact are kept. Each run directory
# gets a download_date.txt. The subtype of each run, its pathotype and how
# the pathotype was established are in samples.tsv.
#
# How the runs were found, searched on 2026-11-28:
#
#   ENA portal API, read_run search:
#     query=tax_tree(11320) AND instrument_platform="OXFORD_NANOPORE"
#     then filtered for H7 in scientific_name / sample_title
#   NCBI E-utilities, esearch on db=sra, one term per neuraminidase subtype:
#     H7N1 AND "platform oxford nanopore"[Properties]
#     H7N2 AND "platform oxford nanopore"[Properties]
#     ... through H7N9 ...
#   NCBI E-utilities, esearch on db=nuccore for the matching HA records:
#     "<strain name>"[All Fields] AND hemagglutinin[All Fields]
#     K2102092[All Fields]
#     H7N6[All Fields] AND "New Zealand"[All Fields] AND 2024[All Fields]
#       AND segment 4[All Fields]
#
# Pathotypes were established by reading the HA1/HA2 junction of the deposited
# HA translation of each strain, not from any published text.
set -uo pipefail

BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
READS=${1:-$BASE/reads}
REFS=${2:-$BASE/deposited_ha}

# run accession and the GenBank HA accession(s) of the same virus
RUNS=(
  "SRR26260576 ON614812,ON614820"
  "SRR31013464 PQ064118"
  "SRR31013468 MH342039"
  "SRR31649752 PQ675396"
)

ENA=https://www.ebi.ac.uk/ena/portal/api/filereport
EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi

mkdir -p "$READS" "$REFS"
ok=0; skip=0; fail=0

fetch_fastq() {  # <url without scheme> <destination>
  curl -sS --fail --retry 5 --retry-all-errors --retry-delay 10 \
       --max-time 3600 -o "$2.part" "https://$1" || return 1
  gzip -t "$2.part" 2>/dev/null || { rm -f "$2.part"; return 1; }
  mv "$2.part" "$2"
}

for entry in "${RUNS[@]}"; do
  run=${entry%% *}
  dir=$READS/$run
  want=$dir/$run.fastq.gz
  mkdir -p "$dir"

  if [ -s "$want" ] && gzip -t "$want" 2>/dev/null; then
    echo "skip   $run (present)"; skip=$((skip+1)); continue
  fi

  url=$(curl -sS --fail --retry 3 --max-time 60 \
    "$ENA?accession=$run&result=read_run&fields=fastq_ftp&format=tsv" \
    | tail -1 | cut -f2 | cut -d';' -f1)
  case $url in
    *ftp.sra.ebi.ac.uk*) ;;
    *) url=ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/0${run: -2}
       url=$url/$run/${run}_1.fastq.gz ;;
  esac

  if fetch_fastq "$url" "$want"; then
    date -u +%Y-%m-%d > "$dir/download_date.txt"
    echo "ok     $run  $(du -h "$want" | cut -f1)"; ok=$((ok+1))
  else
    echo "FAIL   $run"; fail=$((fail+1))
  fi
done

# matching deposited HA sequences, one FASTA per accession
for entry in "${RUNS[@]}"; do
  accs=${entry#* }
  for acc in ${accs//,/ }; do
    out=$REFS/$acc.fasta
    if [ -s "$out" ] && head -1 "$out" | grep -q '^>'; then
      echo "skip   $acc (present)"; continue
    fi
    if curl -sS --fail --retry 3 --max-time 120 -o "$out.part" \
         -G "$EUTILS" --data-urlencode db=nuccore --data-urlencode "id=$acc" \
         --data-urlencode rettype=fasta --data-urlencode retmode=text \
       && head -1 "$out.part" | grep -q '^>'; then
      mv "$out.part" "$out"
      echo "ok     $acc"
    else
      rm -f "$out.part"; echo "FAIL   $acc"; fail=$((fail+1))
    fi
  done
done
date -u +%Y-%m-%d > "$REFS/download_date.txt"

echo "----"
echo "downloaded=$ok  already_present=$skip  failed=$fail"
du -sh "$READS" | cut -f1 | sed 's/^/total reads: /'
