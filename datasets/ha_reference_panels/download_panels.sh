#!/bin/bash
# Download the haemagglutinin panels of this dataset from NCBI nuccore,
# one FASTA per subtype (H1-H16 and influenza B), and write the record of
# what was downloaded into samples.tsv.
#
# Usage: ./download_panels.sh [--force]
#   --force   download again the subtypes whose FASTA is already present
#
# The panels on disk are the download recorded in samples.tsv; running
# this again fetches the records anew.

set -euo pipefail
export LC_ALL=C

BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PANEL_DIR="$BASE/panels"
ACC_DIR="$BASE/accessions"
LOG="$BASE/download.log"
TABLE="$BASE/samples.tsv"

EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
DB=nuccore
CAP=300            # maximum number of records kept per subtype
MIN_LEN=1600       # HA segment is ~1700 nt; shorter records are too partial
MAX_LEN=2000
CHUNK=100          # accessions per efetch request
PAUSE=1            # seconds between requests to NCBI

# Fixed subtype order; reruns must produce byte-identical output.
SUBTYPES="H1 H2 H3 H4 H5 H6 H7 H8 H9 H10 H11 H12 H13 H14 H15 H16 B"

# Subtypes that are common and still circulating are restricted to recently
# released records; for the rare ones everything available is taken.
RECENT="H1 H3 H5 H7 H9 B"
RECENT_FROM=2023/01/01
RECENT_TO=2026/12/31

FORCE=0
[ "${1:-}" = "--force" ] && FORCE=1

mkdir -p "$PANEL_DIR" "$ACC_DIR"

declare -A REQUESTED      # records asked from NCBI, per subtype
# Keep the counts already recorded for subtypes that are not fetched again.
if [ -s "$TABLE" ]; then
    while IFS=$'\t' read -r sub _ _ _ req _; do
        [ "$sub" = "sample" ] || REQUESTED[$sub]="$req"
    done < "$TABLE"
fi

log() {
  printf '%s %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*" | tee -a "$LOG"
}

# Full Entrez query for one subtype, written out here so that the exact query
# is part of the script and of the record table.
build_query() {
    local sub="$1" organism clause date_clause n
    if [ "$sub" = "B" ]; then
        organism='txid11520[Organism:exp]'   # Influenza B virus
        clause=''
    else
        organism='txid11320[Organism:exp]'   # Influenza A virus
        # Subtype names are indexed as whole tokens (H5N1, H5N2, ...), so the
        # haemagglutinin subtype is matched by listing its neuraminidase
        # combinations.
        clause='('
        for n in 1 2 3 4 5 6 7 8 9; do
            [ "$n" = 1 ] || clause="$clause OR "
            clause="$clause${sub}N${n}[All Fields]"
        done
        clause="$clause) AND "
    fi
    date_clause=''
    case " $RECENT " in
        *" $sub "*)
            date_clause=" AND (\"$RECENT_FROM\"[PDAT] : "\
"\"$RECENT_TO\"[PDAT])" ;;
    esac
    printf '%s AND %shemagglutinin[Title] AND %d:%d[SLEN]%s' \
        "$organism" "$clause" "$MIN_LEN" "$MAX_LEN" "$date_clause"
}

# curl with a few retries; no identifying information is sent to NCBI.
fetch() {
    local url="$1"; shift
    local attempt
    for attempt in 1 2 3; do
        if curl -s --fail --max-time 180 "$@" "$url"; then
            return 0
        fi
        sleep $((attempt * 5))
    done
    return 1
}

# Search, then keep an evenly spaced, deterministic subsample of the numerically
# sorted record ids.
select_ids() {
    local query="$1" out="$2"
    fetch "$EUTILS/esearch.fcgi" --data-urlencode "term=$query" \
        -d "db=$DB&retmax=100000&retmode=json" > "$out.json"
    python3 -I - "$out.json" "$out" "$CAP" <<'PY'
import json, sys
src, dest, cap = sys.argv[1], sys.argv[2], int(sys.argv[3])
ids = sorted(set(json.load(open(src))["esearchresult"].get("idlist", [])),
             key=int)
n = len(ids)
if n > cap:
    ids = [ids[round(i * (n - 1) / (cap - 1))] for i in range(cap)]
with open(dest, "w") as fh:
    fh.write("".join(i + "\n" for i in ids))
print(n)
PY
}

# Pattern a record description must match to count as this subtype. The
# subtype is only searchable across all Entrez fields, which also matches
# records that merely mention it, so the descriptions are checked here.
subtype_pattern() {
    if [ "$1" = "B" ]; then
        printf 'Influenza B virus'
    else
        printf '\\(%s(N[1-9])?\\)' "$1"
    fi
}

# Fetch FASTA for the selected ids, keep the records of this subtype and write
# them sorted by accession.
fetch_fasta() {
    local ids="$1" out="$2" pattern="$3" raw="$2.part"
    : > "$raw"
    local chunk
    while read -r chunk; do
        [ -n "$chunk" ] || continue
        fetch "$EUTILS/efetch.fcgi" \
            -d "db=$DB&rettype=fasta&retmode=text&id=$chunk" >> "$raw"
        sleep "$PAUSE"
    done < <(xargs -n "$CHUNK" < "$ids" | tr ' ' ',')
    python3 -I - "$raw" "$out" "$pattern" <<'PY'
import re, sys
raw, out, pattern = sys.argv[1], sys.argv[2], sys.argv[3]
keep = re.compile(pattern)
records, acc, seq = [], None, []
for line in open(raw):
    line = line.rstrip("\n")
    if line.startswith(">"):
        if acc:
            records.append((acc, header, "".join(seq)))
        header = line
        acc = line[1:].split()[0]
        seq = []
    elif line:
        seq.append(line)
if acc:
    records.append((acc, header, "".join(seq)))
records = [r for r in records if keep.search(r[1])]
records.sort(key=lambda r: r[0])
with open(out, "w") as fh:
    for _, header, s in records:
        fh.write(header + "\n")
        for i in range(0, len(s), 70):
            fh.write(s[i:i + 70] + "\n")
PY
    rm -f "$raw"
}

for sub in $SUBTYPES; do
    fasta="$PANEL_DIR/$sub.fasta"
    if [ "$FORCE" -eq 0 ] && [ -s "$fasta" ]; then
        log "$sub: FASTA already present, skipping"
        continue
    fi
    query="$(build_query "$sub")"
    log "$sub: query: $query"
    ids="$PANEL_DIR/.$sub.ids"
    hits="$(select_ids "$query" "$ids" | tail -1)"
    requested="$(wc -l < "$ids" | tr -d ' ')"
    log "$sub: $hits records match, requesting $requested"
    if [ "$requested" -eq 0 ]; then
        log "$sub: no records, no FASTA written"
        rm -f "$ids" "$ids.json"
        continue
    fi
    REQUESTED[$sub]="$requested"
    fetch_fasta "$ids" "$fasta" "$(subtype_pattern "$sub")"
    grep '^>' "$fasta" | sed 's/^>//; s/ .*//' | sort > "$ACC_DIR/$sub.txt"
    log "$sub: downloaded $(grep -c '^>' "$fasta") records"
    rm -f "$ids" "$ids.json"
    sleep "$PAUSE"
done

# The record of the dataset, rebuilt from what is on disk.
{
    printf 'sample\tpanel_path\taccessions_path\trecords\trecords_requested'
    printf '\tdatabase\tquery\tdownload_date\tmin_length\tmedian_length'
    printf '\tmax_length\n'
    for sub in $(printf '%s\n' $SUBTYPES | sort); do
        fasta="$PANEL_DIR/$sub.fasta"
        [ -s "$fasta" ] || continue
        read -r n mn md mx < <(python3 -I - "$fasta" <<'PY'
import sys
lens, cur = [], 0
for line in open(sys.argv[1]):
    if line.startswith(">"):
        if cur:
            lens.append(cur)
        cur = 0
    else:
        cur += len(line.strip())
if cur:
    lens.append(cur)
lens.sort()
m = len(lens) // 2
median = lens[m] if len(lens) % 2 else (lens[m - 1] + lens[m]) // 2
print(len(lens), lens[0], median, lens[-1])
PY
)
        python3 -I - "$sub" "$(build_query "$sub")" "$DB" \
            "$(date -u -r "$fasta" +%F)" "${REQUESTED[$sub]:-$n}" "$n" \
            "$mn" "$md" "$mx" <<'PY'
import csv, sys
sub, query, db, day, requested, n, mn, md, mx = sys.argv[1:10]
csv.writer(sys.stdout, delimiter="\t", lineterminator="\n").writerow(
    [sub, f"panels/{sub}.fasta", f"accessions/{sub}.txt", n, requested,
     db, query, day, mn, md, mx])
PY
    done
} > "$TABLE"

log "wrote $TABLE"
