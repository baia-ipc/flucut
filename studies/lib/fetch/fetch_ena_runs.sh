#!/bin/bash
# Download the FASTQ files of sequencing runs from ENA, with MD5 check.
#
# Usage: fetch_ena_runs.sh <run table> <outdir> [<jobs>]
#   <run table>  tab-separated, with a header naming at least the columns
#                run_accession, fastq_md5 and fastq_ftp (several files
#                per run separated by ";"), as ena_run_table.sh writes;
#                other columns are ignored
#   <outdir>     files go to <outdir>/<run>/
#   <jobs>       downloads at a time, 1 to 4 (default 4)
#
# A file already complete (right MD5) is skipped and a partial file is
# continued, so the script can be run again after an interruption. It
# ends with an error if a file could not be fetched or has a wrong MD5.
set -euo pipefail

[ $# -ge 2 ] || { sed -n '2,/^set /p' "$0" | sed '$d'; exit 2; }
table=$1 outdir=$2 jobs=${3:-4}
(( jobs >= 1 && jobs <= 4 )) || { echo "jobs must be 1 to 4" >&2; exit 2; }

fetch_file() {  # <outdir> <run> <md5> <url without scheme>
  local dir="$1/$2" md5=$3 url=$4 target attempt
  # accession and file name come from the table: accept only plain names
  local plain='^ftp\.sra\.ebi\.ac\.uk/[A-Za-z0-9_./-]+\.fastq\.gz$'
  [[ $2 =~ ^[A-Z]{3}[0-9]+$ && $url =~ $plain && $url != *..* ]] ||
    { echo "unexpected entry: $2 $url" >&2; return 1; }
  target="$dir/${url##*/}"
  mkdir -p "$dir"
  if [[ -f $target ]] && echo "$md5  $target" | md5sum --check --status; then
    echo "complete: $target"; return 0
  fi
  # ENA often closes a transfer early or answers 403 for a while:
  # continue the file after a pause, up to 20 times
  for attempt in $(seq 20); do
    curl -sS --fail -C - -o "$target" "https://$url" 2> /dev/null && break
    sleep 30
  done
  if echo "$md5  $target" | md5sum --check --status 2> /dev/null; then
    echo "fetched:  $target"
  else
    # the partial file is kept, to be continued by the next run; a
    # file which stays wrong must be deleted by hand
    echo "failed:   $target (run the script again)" >&2; return 1
  fi
}
export -f fetch_file

# one line per file: run, md5, url
awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i
            if (!col["run_accession"] || !col["fastq_md5"] ||
                !col["fastq_ftp"]) {
              print "missing column in run table" > "/dev/stderr"; exit 2 }
            next }
  { n = split($col["fastq_ftp"], url, ";"); split($col["fastq_md5"], md5, ";")
    for (i = 1; i <= n; i++) print $col["run_accession"], md5[i], url[i] }
' "$table" | xargs -r -P "$jobs" -n 3 bash -c 'fetch_file "$0" "$@"' "$outdir"
