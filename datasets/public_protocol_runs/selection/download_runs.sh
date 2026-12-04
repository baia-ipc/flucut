#!/bin/bash
# Download the public runs of the manifest into the reads directory of the
# trimmer benchmark, in the layout the benchmark scripts expect:
#   nanopore: reads/<run>/<run>.fastq.gz
#   illumina: reads/<run>/<run>_1.fastq.gz, <run>_2.fastq.gz
# Already complete files are kept. Each run directory gets download_date.txt.
set -uo pipefail

MANIFEST=${1:?manifest.tsv}
READS=${2:?reads directory}
CACHE=${3:-}

mkdir -p "$READS"
ok=0; skip=0; fail=0

fetch() {  # <url> <destination>
  curl -sS --fail --retry 5 --retry-all-errors --retry-delay 10 \
       --max-time 1800 -o "$2.part" "https://$1" || return 1
  gzip -t "$2.part" 2>/dev/null || { rm -f "$2.part"; return 1; }
  mv "$2.part" "$2"
}

while IFS=$'\t' read -r run platform project arm sample; do
  [ "$run" = "run" ] && continue
  [ -z "$run" ] && continue
  dir=$READS/$run
  mkdir -p "$dir"

  # already there and intact?
  if [ "$platform" = nanopore ]; then
    want="$dir/$run.fastq.gz"
    if [ -s "$want" ] && gzip -t "$want" 2>/dev/null; then
      echo "skip   $run (present)"; skip=$((skip+1)); continue
    fi
    # reuse a copy fetched earlier
    if [ -n "$CACHE" ] && [ -s "$CACHE/$run.fastq.gz" ] \
       && gzip -t "$CACHE/$run.fastq.gz" 2>/dev/null; then
      cp "$CACHE/$run.fastq.gz" "$want"
      date -u +%Y-%m-%d > "$dir/download_date.txt"
      echo "cached $run"; ok=$((ok+1)); continue
    fi
  else
    if [ -s "$dir/${run}_1.fastq.gz" ] && [ -s "$dir/${run}_2.fastq.gz" ] \
       && gzip -t "$dir/${run}_1.fastq.gz" 2>/dev/null \
       && gzip -t "$dir/${run}_2.fastq.gz" 2>/dev/null; then
      echo "skip   $run (present)"; skip=$((skip+1)); continue
    fi
  fi

  urls=$(curl -sS --fail --retry 3 --max-time 60 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp&format=tsv" \
    | tail -1 | cut -f2)
  case $urls in
    *ftp.sra.ebi.ac.uk*) ;;
    *) d=ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/0${run: -2}/$run
       if [ "$platform" = nanopore ]; then urls="$d/${run}_1.fastq.gz"
       else urls="$d/${run}_1.fastq.gz;$d/${run}_2.fastq.gz"; fi ;;
  esac

  bad=0
  if [ "$platform" = nanopore ]; then
    # a nanopore run is one file; ENA may name it <run>.fastq.gz or
    # <run>_1.fastq.gz
    u=${urls%%;*}
    fetch "$u" "$dir/$run.fastq.gz" || bad=1
  else
    n=0
    for u in ${urls//;/ }; do
      case $u in *_1.fastq.gz) m=1 ;; *_2.fastq.gz) m=2 ;; *) continue ;; esac
      fetch "$u" "$dir/${run}_${m}.fastq.gz" || bad=1
      n=$((n+1))
    done
    [ "$n" -eq 2 ] || bad=1
  fi

  if [ "$bad" -eq 0 ]; then
    date -u +%Y-%m-%d > "$dir/download_date.txt"
    sz=$(du -sh "$dir" | cut -f1)
    echo "ok     $run  $platform  $project  $arm  $sz"
    ok=$((ok+1))
  else
    echo "FAIL   $run  $platform  $project  $arm"
    fail=$((fail+1))
  fi
done < "$MANIFEST"

echo "----"
echo "downloaded=$ok  already_present=$skip  failed=$fail"
du -sh "$READS" | cut -f1 | sed 's/^/total reads directory: /'
