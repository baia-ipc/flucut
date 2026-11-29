#!/bin/bash
# (c) 2026 Giorgio Gonnella
#
# The I351K artefact in a public Illumina run of H5N1 whose HA consensus
# in GenBank has AAA (Lys) at the codon of the Uni12-like site (the runs
# were found by a scan of the public H5N1 HA records with that codon, see
# benchmark/public_runs/README.md):
#
# 1. the reads (paired, from ENA) and the 8 segments of the consensus of
#    the isolate (GenBank) are downloaded;
# 2. the reads are trimmed by each tool, R1 and R2 as two inputs:
#    - flucut -p illumina, in three configurations: default options
#      (the reads classified against the built-in references); -r off
#      (no references); -r with the 8 segments of the isolate;
#    - cutadapt, the 5' primers (Uni12, Uni13) not anchored, and anchored
#      (^; the reads start inside the tail of the primers, which is not
#      given: up to 2 errors);
#    - BBDuk, the primers as k-mers (k 12, hdist 1) in the first 30
#      bases (ktrim=l);
#    - the trimmer of IRMA-core, the primers as k-mers in the first 30
#      bases;
# 3. the codon is counted in the reads of each tool by where they start
#    (site-codon of eval-tools/amplicon-classifier): the reads of
#    amplicons started before the site (spanning) show the template;
# 4. IRMA FLU assembles the reads of each tool, and the consensus
#    sequences are compared with that of the untrimmed reads (the codon,
#    and the differences in the 8 segments).
#
# Usage: benchmark/public_runs/run-real-illumina.sh <run> <accessions> \
#          <output dir> [<download dir>]
# <accessions>: the 8 segments of the isolate, comma-separated. The reads
# and the segments are downloaded to <download dir> (default: <output
# dir>/download; nothing is downloaded again if it is there), which
# holds nothing else: no program is run from inside it. The programs are
# given in the environment: FLUCUT, IRMA, SAMTOOLS, MINIMAP2 (required);
# IRMA_CORE, BBDUK (optional); cutadapt in the PATH (optional).
# IRMA_JOBS: the IRMA runs at a time (default 1); MEASURE_CPUS: see
# measure.py. Output: <output dir>/speed.tsv (time and memory of the
# trimming, both files), bases.tsv (reads and bases written),
# codons.tsv, consensus.tsv.

set -euo pipefail
run=$1
accessions=$2
out=$3
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
uni12=AGCRAAAGCAGG
uni12a=AGCAAAAGCAGG
uni12g=AGCGAAAGCAGG
uni13=AGTAGAAACAAGG
mkdir -p "$out"
out=$(cd "$out" && pwd)
dl=${4:-$out/download}
mkdir -p "$dl"
dl=$(cd "$dl" && pwd)
isolate=$dl/isolate.fasta
cd "$out"

# 1. the data
if [ ! -s "$dl/${run}_2.fastq.gz" ]; then
  urls=$(curl -sS --fail --retry 3 "https://www.ebi.ac.uk/ena/portal/api/\
filereport?accession=$run&result=read_run&fields=fastq_ftp" \
    | tail -1 | cut -f2 || true)
  # (if the file list is not available: the paths of ENA for the run
  # accessions of 8 digits, e.g. SRR34913296: SRR349/096/SRR34913296)
  case $urls in
    *ftp.sra.ebi.ac.uk*) ;;
    *) dir=ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/0${run: -2}/$run
       urls="$dir/${run}_1.fastq.gz;$dir/${run}_2.fastq.gz" ;;
  esac
  for url in ${urls//;/ }; do
    curl -sS --fail --retry 5 --retry-all-errors --retry-delay 10 \
      -o "$dl/$(basename "$url")" "https://$url"
  done
fi
if [ ! -s "$isolate" ]; then
  curl -sS --fail --retry 5 --retry-all-errors --retry-delay 10 \
    -o "$isolate" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/\
efetch.fcgi?db=nuccore&id=$accessions&rettype=fasta&retmode=text"
fi
[ -s "$dl/download_date.txt" ] || date -u +%Y-%m-%d > "$dl/download_date.txt"
# the HA (segment 4) and its Uni12-like site (12 bases, 1-based start;
# the codon is its bases 5-7), searched near position 1050
read -r ha site < <(python3 -I - "$isolate" <<'EOF'
import re, sys
seqs, name = {}, None
for line in open(sys.argv[1]):
  line = line.strip()
  if line.startswith(">"):
    name = line[1:].split()[0]
    seqs[name] = [line]
  else:
    seqs[name].append(line.upper())
for name, lines in seqs.items():
  if "segment 4" in lines[0]:
    ha = "".join(lines[1:])
    # the template (AGCTATAGCAGG), the primer (AGCAAAAGCAGG) and the
    # forms between them
    m = re.search("[AG]GC[AGT]A[AT]AGCAGG", ha[1000:1100])
    print(name, m.start() + 1001)
EOF
)
codon=$(( site + 4 ))
printf 'run\t%s\nHA\t%s\nsite\t%s\ncodon\t%s\n' $run $ha $site $codon \
  > site.tsv

# 2. the reads trimmed by each tool (<tool>_1.fastq.gz, <tool>_2...),
#    timed (measure.py: wall s, CPU s, peak MB, load, CPU s of other
#    programs; both files) in speed.tsv
measure="python3 -I $here/../scoring/measure.py"
printf 'run\ttool\twall_s\tcpu_s\tpeak_mb\tload1\tother_cpu_s\n' > speed.tsv
timed() { $measure "$1" "$2" | sed "s/^/$run\t/" >> speed.tsv; }
tools="untrimmed"
r1=$dl/${run}_1.fastq.gz
r2=$dl/${run}_2.fastq.gz
ln -sf $r1 untrimmed_1.fastq.gz
ln -sf $r2 untrimmed_2.fastq.gz
rm -rf flucut flucut-r-off flucut-isolate
timed flucut "$FLUCUT -q -p illumina -o flucut $r1 $r2"
timed flucut-r-off "$FLUCUT -q -p illumina -r off -o flucut-r-off $r1 $r2"
timed flucut-isolate "$FLUCUT -q -p illumina -r $isolate \
  -o flucut-isolate $r1 $r2"
for t in flucut flucut-r-off flucut-isolate; do
  tools="$tools $t"
  for i in 1 2; do
    ln -sf $t/${run}_$i.fastq.gz ${t}_$i.fastq.gz
  done
done
if command -v cutadapt > /dev/null; then
  tools="$tools cutadapt cutadapt-anchored"
  timed cutadapt "for i in 1 2; do cutadapt -j 4 -e 0.2 -m 1 \
    -g $uni12 -g $uni13 -o cutadapt_\$i.fastq.gz $dl/${run}_\$i.fastq.gz \
    > cutadapt_\$i.log; done"
  timed cutadapt-anchored "for i in 1 2; do cutadapt -j 4 -e 0.2 -m 1 \
    -g ^$uni12a -g ^$uni12g -g ^$uni13 -o cutadapt-anchored_\$i.fastq.gz \
    $dl/${run}_\$i.fastq.gz > cutadapt-anchored_\$i.log; done"
fi
if [ -n "${BBDUK:-}" ]; then
  tools="$tools bbduk"
  printf '>uni12A\n%s\n>uni12G\n%s\n>uni13\n%s\n' $uni12a $uni12g $uni13 \
    > primers.fasta
  timed bbduk "for i in 1 2; do $BBDUK in=$dl/${run}_\$i.fastq.gz \
    out=bbduk_\$i.fastq.gz ref=primers.fasta k=12 mink=8 hdist=1 \
    ktrim=l restrictleft=30 minlen=1 threads=4 -Xmx2g ow=t \
    2> bbduk_\$i.log; done"
fi
if [ -n "${IRMA_CORE:-}" ]; then
  tools="$tools irma-core"
  [ -s primers.fasta ] || printf '>uni12A\n%s\n>uni12G\n%s\n>uni13\n%s\n' \
    $uni12a $uni12g $uni13 > primers.fasta
  timed irma-core "for i in 1 2; do $IRMA_CORE trimmer \
    $dl/${run}_\$i.fastq.gz -o irma-core_\$i.fastq -P primers.fasta \
    --p-kmer-length 12 --p-fuzzy --p-restrict 30 2> irma-core_\$i.log; \
    gzip -f irma-core_\$i.fastq; done"
fi

# 3. the codon in the reads of each tool, and the bases written
printf 'run\treads\tclass\tcodon\tstrand\tcount\n' > codons.tsv
site_codon=${SITE_CODON:-$here/../../eval-tools/amplicon-classifier/site-codon}
"$SAMTOOLS" faidx "$isolate" "$ha" > ha.fasta
printf 'run\ttool\treads\tbases\n' > bases.tsv
for t in $tools; do
  printf '%s\t%s\t%s\n' $run $t "$(gzip -dc ${t}_1.fastq.gz \
    ${t}_2.fastq.gz | awk 'NR % 4 == 2 { n++; b += length($0) }
    END { print n "\t" b }')" >> bases.tsv
  "$site_codon" -r ha.fasta --codon $((codon - 1)) --site $((site - 1)) \
    --preset sr -t 4 --sample $run --read-set $t \
    ${t}_1.fastq.gz ${t}_2.fastq.gz | tail -n +2 >> codons.tsv
done

# 4. the consensus of IRMA
for t in $tools; do
  rm -rf irma_$t
  "$IRMA" FLU ${t}_1.fastq.gz ${t}_2.fastq.gz irma_$t > irma_$t.log 2>&1 \
    || true &
  while [ "$(jobs -rp | wc -l)" -ge "${IRMA_JOBS:-1}" ]; do wait -n; done
done
wait
printf 'run\treads\tsegment\tlength\tcodon\tdifferences_to_untrimmed\n' \
  > consensus.tsv
python3 -I - $run $site $tools >> consensus.tsv <<'EOF'
import glob, os, sys
import edlib
run, site, tools = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
def read(path):
  return "".join(l.strip() for l in open(path) if not l.startswith(">"))
for f in sorted(glob.glob("irma_untrimmed/A_*.fasta")):
  seg = os.path.basename(f)[2:-6]
  ref = read(f).upper()
  for t in tools:
    g = "irma_%s/%s" % (t, os.path.basename(f))
    if not os.path.exists(g):
      print("%s\t%s\t%s\tNA\tNA\tNA" % (run, t, seg))
      continue
    s = read(g).upper()
    d = edlib.align(s, ref)["editDistance"]
    codon = "NA"
    if seg.startswith("HA"):
      # the codon, after the 10 bases before the site (in the isolate
      # consensus and in that of the untrimmed reads, the same length)
      i = s.find(ref[site - 11:site - 1])
      codon = s[i + 14:i + 17] if i >= 0 else "not found"
    print("%s\t%s\t%s\t%d\t%s\t%d" % (run, t, seg, len(s), codon, d))
EOF
cat site.tsv speed.tsv bases.tsv codons.tsv consensus.tsv
