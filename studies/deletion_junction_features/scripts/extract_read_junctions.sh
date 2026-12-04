#!/bin/bash
# Keep, from the read table of the classifier for one sample, the amplicons
# with an internal deletion: read, unit, reference, strand, deletions (deleted
# intervals of the reference, 1-based, inclusive, comma-separated).
# Only these rows are kept: the per-read table is read once, and the
# later steps read only the amplicons with a deletion.
#
# Usage: extract_read_junctions.sh CLASSIFIER_DIR OUT.tsv.gz
set -euo pipefail
classifier=$1
out=$2
mkdir -p "$(dirname "$out")"
tmp="$out.tmp"
zcat "$classifier/reads.tsv.gz" |
  awk -F'\t' -v OFS='\t' '
    NR == 1 {
      for (i = 1; i <= NF; i++) col[$i] = i
      print "read", "unit", "reference", "strand", "deletions"
      next
    }
    $col["deletions"] != "." {
      print $col["read"], $col["unit"], $col["reference"], $col["strand"],
            $col["deletions"]
    }' |
  gzip -n -c > "$tmp"
mv "$tmp" "$out"
