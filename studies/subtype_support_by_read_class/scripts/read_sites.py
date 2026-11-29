"""The HA cleavage site read from the reads of each HA subtype.

The HA reads of a sample are taken apart by the subtype of their best
match in the panel (best_match.py, every read class together). For each
subtype with at least <min reads> reads, every read is translated in the
six frames; where the fusion peptide is found exactly, the eight
residues before it are the cleavage site of that read. Reads in which
the peptide is not found are not counted, so the counts are of readable
reads, not of all of them.

Output (sorted by sample, subtype, reads of the site, site): sample,
subtype, reads (of the subtype), reads_with_peptide, site, site_reads,
share (of the reads with the peptide).

Usage:
  read_sites.py <map dir> <flucut dir> <samples> <peptide> <min reads> \\
      <out.tsv>

<samples> is a file with one sample per line; <map dir> holds
<sample>/<class>.best.tsv, <flucut dir> <sample>/*.<class>.fastq.gz.
"""

import collections
import csv
import glob
import gzip
import os
import sys

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {a + b + c: AMINO[16 * i + 4 * j + k]
          for i, a in enumerate(BASES) for j, b in enumerate(BASES)
          for k, c in enumerate(BASES)}
SITE_LENGTH = 8


def translate(seq):
  return "".join(CODONS.get(seq[i:i + 3].upper(), "X")
                 for i in range(0, len(seq) - 2, 3))


def frames(seq):
  other = seq.translate(COMPLEMENT)[::-1]
  for strand in (seq, other):
    for offset in range(3):
      yield translate(strand[offset:])


def site_of(seq, peptide):
  """The residues before the first exact match of <peptide> in a frame
  of <seq> (None if there is none)."""
  for protein in frames(seq):
    position = protein.find(peptide)
    if position >= SITE_LENGTH:
      return protein[position - SITE_LENGTH:position]
  return None


def read_fastq(path):
  """(name, sequence) of each record."""
  with gzip.open(path, "rt") as f:
    while True:
      head = f.readline()
      if not head:
        return
      seq = f.readline().strip()
      f.readline()
      f.readline()
      yield head[1:].split()[0], seq


def ha_subtypes(best):
  """The HA subtype of the best match of each HA read, by read name."""
  with open(best) as f:
    return {r["read"]: r["subtype"] for r in csv.DictReader(f,
                                                            delimiter="\t")
            if r["gene"] == "HA"}


def sample_sites(mapdir, flucutdir, sample, peptide):
  """For each HA subtype: (reads, Counter of sites)."""
  reads = collections.Counter()
  sites = collections.defaultdict(collections.Counter)
  for best in sorted(glob.glob(os.path.join(mapdir, sample,
                                            "*.best.tsv"))):
    read_class = os.path.basename(best)[:-len(".best.tsv")]
    subtype_of = ha_subtypes(best)
    for fastq in glob.glob(os.path.join(flucutdir, sample,
                                        "*.%s.fastq.gz" % read_class)):
      for name, seq in read_fastq(fastq):
        subtype = subtype_of.get(name)
        if not subtype:
          continue
        reads[subtype] += 1
        site = site_of(seq, peptide)
        if site:
          sites[subtype][site] += 1
  return {s: (reads[s], sites[s]) for s in reads}


def main():
  if len(sys.argv) != 7:
    sys.exit(__doc__)
  mapdir, flucutdir, samples, peptide, min_reads, out = sys.argv[1:]
  with open(samples) as f:
    names = [line.strip() for line in f if line.strip()]
  rows = []
  for sample in names:
    found = sample_sites(mapdir, flucutdir, sample, peptide)
    for subtype, (reads, sites) in found.items():
      if reads < int(min_reads):
        continue
      readable = sum(sites.values())
      for site, n in sites.items():
        rows.append((sample, subtype, reads, readable, site, n,
                     "%.4f" % (n / readable)))
  rows.sort(key=lambda r: (r[0], r[1], -r[5], r[4]))
  with open(out, "w") as f:
    f.write("sample\tsubtype\treads\treads_with_peptide\tsite\tsite_reads"
            "\tshare\n")
    for row in rows:
      f.write("\t".join(str(v) for v in row) + "\n")


if __name__ == "__main__":
  main()
