# (c) 2026 Giorgio Gonnella
"""The trimming tools of the comparison, each configuration defined once.

A configuration is a tool (a family below) and its parameters. For each
one this script writes the shell script that trims the reads, so that
the trimming scored, the trimming timed and the command line printed in
the tables are the same commands. The programs are called by their
names (flucut, cutadapt, bbduk.sh, irma-core, porechop_abi, dorado,
fastp, fastplong, minimap2, samtools, ivar, barbell): put them in the
PATH.

The primers are those of the default scheme of influenza A
(uni12-mbt13): the untailed degenerate Uni12 (AGCRAAAGCAGG) at the start
of each segment, the tailed Uni13 (ACGCGTGATCAGTAGAAACAAGG) at its end.

The families and their parameters (the defaults in brackets):

  untrimmed      the reads as they are
  flucut         opts: the options of flucut [none: its defaults];
                 {genome} in them stands for the true genome
  cutadapt       anchor (0: the primers searched anywhere, 5' adapter
                 -g and 3' adapter -a; 1: anchored, ^ and $, the read
                 must start or end with the primer) [0]; e: errors per
                 base [0.1, the default of cutadapt]; O: the shortest
                 partial match [3]
  bbduk          k [12], mink [0: none], hdist [1], window: the bases of
                 each end searched (restrictleft, restrictright) [100];
                 two passes, the left end and then the right end
  irma-core      window [40] (--p-restrict), k [12] (--p-kmer-length),
                 fuzzy [1] (--p-fuzzy: one mismatch)
  porechop       end_threshold, extra_end_trim [the defaults of the
                 program, if not given], split [1: reads split at a
                 primer in their middle; 0: --no_split]
  dorado         dorado trim with the primers as custom primers; on
                 barcoded reads dorado demux first
  fastp          the primers as they are read at the 3' end of a read
                 (either orientation) as adapters (--adapter_fasta),
                 the filters off: fastp trims an adapter at the 3'
                 end and the bases after it, and cannot remove a
                 primer at the 5' end
  fastplong      d [0.25] (--distance_threshold), ext [10]
                 (--trimming_extension), split [1: chimeras split at
                 an internal adapter; 0: --disable_chimera_splitting];
                 the filters off
  ivar           ivar trim of the reads mapped (minimap2) to the true
                 genome, the primer intervals at the ends of each
                 segment; soft-clipped ends removed
  ampliconclip   samtools ampliconclip, the same mapping and intervals
  barbell        extended [0; 1: --use-extended]: barcoded reads only

Usage:
  python3 -I benchmark/trimmers/trimmers.py script <family> <outdir> <reads>
      [--genome F] [--barcodes F] [--threads N] [--params <text>]
      [<param>=<value>...]
  python3 -I benchmark/trimmers/trimmers.py grid <family>

script prints the shell script: it writes <outdir>/trimmed.fastq.gz
(and the other files of the tool in <outdir>), removing <outdir>
first. The lines after "# command" are the command lines. grid prints
the parameter sets tried when tuning a family, one per line.
--params gives the
parameters as one text, quoted as in the shell (e.g.
"opts='-r off --virus a'").
"""

import itertools
import shlex
import sys

UNI12 = "AGCRAAAGCAGG"
UNI12_FORMS = ("AGCAAAAGCAGG", "AGCGAAAGCAGG")
MBT13 = "ACGCGTGATCAGTAGAAACAAGG"
COMPLEMENT = str.maketrans("ACGTRYN", "TGCAYRN")


def revcomp(seq):
  return seq.translate(COMPLEMENT)[::-1]


RC_MBT13 = revcomp(MBT13)
# the primers as a FASTA file of the tools which take one: the two forms
# of the degenerate Uni12, and the tailed Uni13
PRIMERS_FASTA = ">uni12A\\n%s\\n>uni12G\\n%s\\n>mbtuni13\\n%s\\n" % (
    UNI12_FORMS[0], UNI12_FORMS[1], MBT13)
# the primers as they are read at the 3' end of a read, in either
# orientation (tools which trim a 3' adapter and all the bases after it)
PRIMERS_3_FASTA = (
    ">mbtuni13_rc\\n%s\\n>uni12A_rc\\n%s\\n>uni12G_rc\\n%s\\n" % (
        RC_MBT13, revcomp(UNI12_FORMS[0]), revcomp(UNI12_FORMS[1])))
# the primers in both orientations (fastplong, which searches both ends)
PRIMERS_BOTH_FASTA = PRIMERS_FASTA + PRIMERS_3_FASTA

# the primer intervals of each segment of the genome, for the tools which
# trim by position: the first 12 and the last 13 bases
PRIMER_BED = """samtools faidx "$genome"
awk -v OFS='\\t' '{ print $1, 0, 12, "uni12_" $1, 0, "+"
                   print $1, $2 - 13, $2, "uni13_" $1, 0, "-" }' \\
  "$genome.fai" > "$out/primers.bed"
minimap2 -ax map-ont -t "$threads" "$genome" "$reads" 2> "$out/minimap2.log" \\
  | samtools view -b -F 0x904 - | samtools sort -o "$out/mapped.bam" -
samtools index "$out/mapped.bam"
"""

# a BAM file to FASTQ, without the soft-clipped ends: <bam>
BAM_TO_FASTQ = """samtools view "%s" | awk -F'\\t' -v OFS='\\n' '
  { c = $6; s = $10; q = $11; l = 0; r = 0
    if (match(c, /^[0-9]+S/)) l = substr(c, RSTART, RLENGTH - 1) + 0
    if (match(c, /[0-9]+S$/)) r = substr(c, RSTART, RLENGTH - 1) + 0
    n = length(s) - l - r
    if (n > 0) print "@" $1, substr(s, l + 1, n), "+", substr(q, l + 1, n) }' \\
  | gzip > "$out/trimmed.fastq.gz"
"""


def untrimmed(p):
  return 'cp "$reads" "$out/trimmed.fastq.gz"\n'


def flucut(p):
  opts = p.get("opts", "").replace("{genome}", '"$genome"')
  return ('flucut -q -j "$threads" %s-o "$out/flucut" "$reads"\n'
          'ln -s flucut/reads.fastq.gz "$out/trimmed.fastq.gz"\n'
          % (opts + " " if opts else ""))


def cutadapt(p):
  left, right = UNI12, RC_MBT13
  if p.get("anchor", "0") == "1":
    left, right = "^" + left, right + "$"
  return ('cutadapt -j "$threads" -e %s -O %s --revcomp -n 2 -m 1 -g %s '
          '-a %s \\\n  -o "$out/trimmed.fastq.gz" "$reads" '
          '> "$out/cutadapt.log"\n'
          % (p.get("e", "0.1"), p.get("O", "3"), left, right))


def bbduk(p):
  k, hdist, window = p.get("k", "12"), p.get("hdist", "1"), \
      p.get("window", "100")
  mink = p.get("mink", "0")
  common = "ref=$out/primers.fasta k=%s %shdist=%s rcomp=t " \
      "threads=$threads -Xmx2g ow=t" % (
          k, "mink=%s " % mink if mink != "0" else "", hdist)
  return ('printf "%s" > "$out/primers.fasta"\n'
          'bbduk.sh in="$reads" out="$out/left.fastq.gz" ktrim=l '
          'restrictleft=%s \\\n  %s 2> "$out/bbduk-left.log"\n'
          'bbduk.sh in="$out/left.fastq.gz" out="$out/trimmed.fastq.gz" '
          'ktrim=r \\\n  restrictright=%s minlen=1 %s '
          '2> "$out/bbduk-right.log"\n'
          % (PRIMERS_FASTA, window, common, window, common))


def irma_core(p):
  fuzzy = " --p-fuzzy" if p.get("fuzzy", "1") == "1" else ""
  return ('printf "%s" > "$out/primers.fasta"\n'
          'irma-core trimmer "$reads" -o "$out/trimmed.fastq" '
          '-P "$out/primers.fasta" \\\n  --p-kmer-length %s%s '
          '--p-restrict %s -n 1 2> "$out/irma-core.log"\n'
          'gzip "$out/trimmed.fastq"\n'
          % (PRIMERS_FASTA, p.get("k", "12"), fuzzy, p.get("window", "40")))


def porechop(p):
  opts = ""
  for key in ("end_threshold", "extra_end_trim"):
    if key in p:
      opts += " --%s %s" % (key, p[key])
  if p.get("split", "1") == "0":
    opts += " --no_split"
  adapters = "uni12A\\n%s\\n%s\\nuni12G\\n%s\\n%s\\n" % (
      UNI12_FORMS[0], RC_MBT13, UNI12_FORMS[1], RC_MBT13)
  return ('printf "%s" > "$out/adapters.txt"\n'
          'porechop_abi -i "$reads" -o "$out/trimmed.fastq.gz" '
          '-cap "$out/adapters.txt" -ddb \\\n  -t "$threads"%s '
          '> "$out/porechop.log" 2>&1\n' % (adapters, opts))


def dorado(p):
  primers = ""
  for name, form in zip("AG", UNI12_FORMS):
    primers += ">uni12%s_front\\tet:Z:primer\\tsk:Z:ANY\\n%s\\n" % (name, form)
    primers += ">uni12%s_rear\\tet:Z:primer\\tsk:Z:ANY\\n%s\\n" % (name, MBT13)
  script = 'printf "%s" > "$out/primers.fasta"\ninput=$reads\n' % primers
  script += ('if [ -n "$barcodes" ]; then\n'
             '  dorado demux --kit-name SQK-NBD114-24 --emit-fastq '
             '-o "$out/demux" -t "$threads" \\\n    "$reads" '
             '2> "$out/demux.log"\n'
             '  find "$out/demux" -name \'*.fastq\' | sort '
             '| xargs cat > "$out/demuxed.fastq"\n'
             '  input=$out/demuxed.fastq\n'
             'fi\n')
  script += ('dorado trim -k SQK-LSK114 --primer-sequences '
             '"$out/primers.fasta" --emit-fastq \\\n  -t "$threads" '
             '"$input" 2> "$out/dorado.log" | gzip > "$out/trimmed.fastq.gz"\n')
  return script


def fastp(p):
  return ('printf "%s" > "$out/primers.fasta"\n'
          'fastp -i "$reads" -o "$out/trimmed.fastq.gz" '
          '--adapter_fasta "$out/primers.fasta" \\\n  -Q -L -G -w "$threads" '
          '-j "$out/fastp.json" -h "$out/fastp.html" 2> "$out/fastp.log"\n'
          % PRIMERS_3_FASTA)


def fastplong(p):
  split = "" if p.get("split", "1") == "1" else \
      " --disable_chimera_splitting"
  return ('printf "%s" > "$out/primers.fasta"\n'
          'fastplong -i "$reads" -o "$out/trimmed.fastq.gz" '
          '--adapter_fasta "$out/primers.fasta" \\\n  -d %s '
          '--trimming_extension %s%s -Q -L -w "$threads" \\\n  '
          '-j "$out/fastplong.json" -h "$out/fastplong.html" '
          '2> "$out/fastplong.log"\n'
          % (PRIMERS_BOTH_FASTA, p.get("d", "0.25"), p.get("ext", "10"),
             split))


def ivar(p):
  return (PRIMER_BED +
          'ivar trim -i "$out/mapped.bam" -b "$out/primers.bed" '
          '-p "$out/ivar" -e -q 0 -m 1 \\\n  > "$out/ivar.log"\n' +
          BAM_TO_FASTQ % "$out/ivar.bam")


def ampliconclip(p):
  return (PRIMER_BED +
          'samtools ampliconclip --hard-clip --both-ends '
          '-b "$out/primers.bed" \\\n  -o "$out/clipped.bam" '
          '"$out/mapped.bam" 2> "$out/ampliconclip.log"\n' +
          BAM_TO_FASTQ % "$out/clipped.bam")


BARBELL_FILTERS = [
    "Ftag[fw, *, @left(0..250), >>]__Rtag[<<, rc, *, @right(0..250)]",
    "Rtag[fw, *, @left(0..250), >>]__Ftag[<<, rc, *, @right(0..250)]",
    "Ftag[fw, *, @left(0..250), >>]__Ftag[<<, rc, *, @right(0..250)]",
    "Rtag[fw, *, @left(0..250), >>]__Rtag[<<, rc, *, @right(0..250)]",
    "Ftag[fw, *, @left(0..250), >>]",
    "Rtag[fw, *, @left(0..250), >>]",
    "Ftag[<<, rc, *, @right(0..250)]",
    "Rtag[<<, rc, *, @right(0..250)]"]


def barbell(p):
  extended = " --use-extended" if p.get("extended", "0") == "1" else ""
  return ("awk -v p=%s '/^>/ { print; next } { print $0 p }' "
          '"$barcodes" > "$out/left.fasta"\n'
          "awk -v p=%s '/^>/ { print; next } { print $0 p }' "
          '"$barcodes" > "$out/right.fasta"\n'
          "printf '%%s\\n' %s \\\n  > \"$out/filters.txt\"\n"
          'barbell annotate -q "$out/left.fasta,$out/right.fasta" '
          '-b Ftag,Rtag -i "$reads" \\\n  -o "$out/anno.tsv" -t "$threads"%s '
          '> "$out/annotate.log" 2>&1\n'
          'barbell filter -i "$out/anno.tsv" -f "$out/filters.txt" '
          '-o "$out/filtered.tsv" \\\n  > "$out/filter.log" 2>&1\n'
          'barbell trim -i "$out/filtered.tsv" -r "$reads" '
          '-o "$out/trimmed" --no-orientation \\\n  --no-flanks '
          '--sort-labels > "$out/trim.log" 2>&1\n'
          'find "$out/trimmed" -name \'*.fastq\' | sort | xargs cat '
          '| gzip > "$out/trimmed.fastq.gz"\n'
          % (UNI12, MBT13, " ".join("'%s'" % f for f in BARBELL_FILTERS),
             extended))


FAMILIES = {
    "untrimmed": untrimmed, "flucut": flucut, "cutadapt": cutadapt,
    "bbduk": bbduk, "irma-core": irma_core, "porechop": porechop,
    "dorado": dorado, "fastp": fastp, "fastplong": fastplong,
    "ivar": ivar, "ampliconclip": ampliconclip, "barbell": barbell}

# the parameter sets tried when tuning (a list of {name: values})
# (a grid reaches beyond the value chosen on each side where the tool
# allows it: a value chosen at an edge of the grid is no optimum)
GRIDS = {
    # (cutadapt 5.2 stops on an assertion of --revcomp with the anchored
    # primers at -e 0.35, so the error rate goes to 0.3)
    "cutadapt": [{"anchor": ["0", "1"],
                  "e": ["0.05", "0.1", "0.15", "0.2", "0.25", "0.3"],
                  "O": ["3", "6", "9", "12"]}],
    "bbduk": [{"k": ["10", "11", "12"], "mink": ["0", "4", "6", "8"],
               "hdist": ["0", "1", "2", "3"],
               "window": ["25", "40", "60", "80", "100", "150"]}],
    "irma-core": [{"window": ["25", "40", "60", "80", "100", "150"],
                   "k": ["6", "7", "8", "10", "12"], "fuzzy": ["0", "1"]}],
    "porechop": [{"end_threshold": ["40", "45", "50", "60", "70", "75",
                                    "80", "90", "95"],
                  "extra_end_trim": ["0", "2"], "split": ["0", "1"]}],
    "fastplong": [{"d": ["0.1", "0.15", "0.2", "0.25", "0.3", "0.35"],
                   "ext": ["0", "10"], "split": ["0", "1"]}],
}


def grid(family):
  """The parameter sets of the tuning of a family, as k=v strings."""
  for block in GRIDS.get(family, []):
    keys = sorted(block)
    for values in itertools.product(*(block[k] for k in keys)):
      yield " ".join("%s=%s" % kv for kv in zip(keys, values))


def script(family, outdir, reads, genome, barcodes, threads, params):
  return ("#!/bin/bash\nset -euo pipefail\n"
          "out=%s\nreads=%s\ngenome=%s\nbarcodes=%s\nthreads=%d\n"
          'rm -rf "$out"\nmkdir -p "$out"\n# command\n%s'
          % (quote(outdir), quote(reads), quote(genome), quote(barcodes),
             threads, FAMILIES[family](params)))


def quote(text):
  return "'%s'" % text.replace("'", "'\\''")


def main():
  args = sys.argv[1:]
  if len(args) == 2 and args[0] == "grid" and args[1] in FAMILIES:
    for line in grid(args[1]):
      print(line)
    return
  if len(args) < 4 or args[0] != "script" or args[1] not in FAMILIES:
    sys.exit(__doc__)
  family, outdir, reads = args[1:4]
  opts = {"--genome": "", "--barcodes": "", "--threads": "4"}
  params = {}
  rest = args[4:]
  while rest:
    item = rest.pop(0)
    if item == "--params" and rest:
      rest = shlex.split(rest.pop(0)) + rest
    elif item in opts and rest:
      opts[item] = rest.pop(0)
    elif "=" in item and not item.startswith("-"):
      key, _, value = item.partition("=")
      params[key] = value
    else:
      sys.exit("unknown argument: %s\n%s" % (item, __doc__))
  sys.stdout.write(script(family, outdir, reads, opts["--genome"],
                          opts["--barcodes"], int(opts["--threads"]),
                          params))


if __name__ == "__main__":
  main()
