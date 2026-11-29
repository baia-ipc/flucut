#!/bin/bash
# Download files of a Zenodo record and check their MD5 sums.
#
# Usage: fetch_zenodo_files.sh <record> <outdir> [<file>...]
#   <record>  Zenodo record number, e.g. 20511452
#   <outdir>  folder for the files (created)
#   <file>    names of the files to fetch; all files of the record if none
#
# The file list, sizes and MD5 sums come from the Zenodo API and are
# saved as <outdir>/zenodo_<record>_files.tsv (name, bytes, md5, url).
# A file already complete (right MD5) is skipped; a partial file is
# continued. One download at a time.
set -euo pipefail

record=$1 outdir=$2; shift 2
mkdir -p "$outdir"
table="$outdir/zenodo_${record}_files.tsv"

curl -sS --fail --retry 5 "https://zenodo.org/api/records/$record" \
  | jq -r '.files[] | [.key, .size, (.checksum | sub("^md5:"; "")),
                       .links.self] | @tsv' > "$table"

md5_ok() { [[ -f $1 ]] && [[ $(md5sum < "$1" | cut -d' ' -f1) == "$2" ]]; }

while IFS=$'\t' read -r name bytes md5 url; do
  if (( $# > 0 )) && [[ " $* " != *" $name "* ]]; then continue; fi
  # file names come from the record: keep only the last path component
  target="$outdir/$(basename -- "$name")"
  if md5_ok "$target" "$md5"; then
    echo "complete: $target"; continue
  fi
  curl -sS --fail --location --retry 10 --retry-delay 30 -C - \
    -o "$target" -- "$url"
  if md5_ok "$target" "$md5"; then
    echo "fetched:  $target ($bytes bytes, md5 $md5)"
  else
    echo "MD5 mismatch: $target" >&2; exit 1
  fi
done < "$table"
