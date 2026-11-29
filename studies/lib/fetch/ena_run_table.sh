#!/bin/bash
# Write the table of all runs of a BioProject, from the ENA portal API:
# one line per run with sample name, layout, instrument, library, read
# and base counts, and the size, MD5 sum and URL of each FASTQ file
# (the two mates separated by ";").
#
# Usage: ena_run_table.sh <bioproject> > runs.tsv
set -euo pipefail

[ $# -eq 1 ] || { sed -n '2,/^set /p' "$0" | sed '$d'; exit 2; }
bioproject=$1
fields=run_accession,experiment_accession,sample_accession,sample_alias
fields+=,scientific_name,library_layout,library_strategy,library_source
fields+=,library_selection,instrument_model,read_count,base_count
fields+=,fastq_bytes,fastq_md5,fastq_ftp,collection_date,country,first_public

curl -sS --fail --retry 5 --get "https://www.ebi.ac.uk/ena/portal/api/filereport" \
  --data-urlencode "accession=$bioproject" \
  --data-urlencode "result=read_run" \
  --data-urlencode "fields=$fields" \
  --data-urlencode "format=tsv" \
  --data-urlencode "limit=0" \
  | awk 'NR == 1 { print; next } { print | "sort -t\"\t\" -k4,4" }'
