#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write the genomes of this dataset (genomes.tsv), eight segments each.

A genome is either a FASTA file (the genome of another dataset, only
renamed) or the directory amended_consensus/ of an IRMA run of raw reads
(<run>_1.fa ... <run>_8.fa, segments 1 to 8). The IRMA consensus covers the
coding sequence; each segment is completed at both ends from the built-in
reference of flucut closest to it (its untranslated bases), and the
conserved termini are set: Uni12 (AGCGAAAGCAGG in segments 1-3, AGCAAAAGCAGG
in 4-8) at the start and the Uni13 site (CCTTGTTTCTACT) at the end. An N or
an ambiguity code of the consensus is replaced by the base of that
reference. The genome is checked: eight segments, a stop-free reading frame
of the length of the protein in the HA, NA, PB2, M and NS segments.

Usage: make_genomes.py <genomes.tsv> <data root> <built-in references.fasta>
  Writes references/simulated_illumina_circulating_strains/genomes/
  <label>.fasta ("<label>_<gene> segment <n>" headers) and checks.tsv
  (per genome and segment: length, longest reading frame, bases replaced,
  the reference used, its identity to the consensus).
"""

import csv
import glob
import os
import re
import sys

import edlib

GENES = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
UNI13_SITE = "CCTTGTTTCTACT"
# the shortest reading frame (residues) of a complete protein
MIN_ORF = {"PB2": 750, "HA": 540, "NA": 400, "MP": 240, "NS": 200}
CODES = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
SET = "simulated_illumina_circulating_strains"
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AMINO[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}


def uni12(n):
  return "AGCGAAAGCAGG" if n <= 3 else "AGCAAAAGCAGG"


def read_fasta(path):
  records, name = [], None
  for line in open(path):
    if line.startswith(">"):
      name = line[1:].strip()
      records.append([name, []])
    elif name is not None:
      records[-1][1].append(line.strip().upper())
  return [(h, "".join(s)) for h, s in records]


def references(path):
  """{segment: [sequence]} of the influenza A references with a terminus
  at both ends."""
  found = {n: [] for n in range(1, 9)}
  for header, seq in read_fasta(path):
    m = re.search(r"segment (\d)", header)
    if "Influenza A" in header and m and re.match(r"AGC.AAAGCAGG", seq) \
       and seq.endswith("CCTTGTTTCTACT"):
      found[int(m.group(1))].append(seq)
  return found


def closest(core, candidates):
  """(reference, alignment) of the candidate holding the consensus with
  the fewest differences."""
  best = None
  for ref in candidates:
    res = edlib.align(core, ref, mode="HW", task="path")
    if best is None or res["editDistance"] < best[1]["editDistance"]:
      best = (ref, res)
  return best


def reference_bases(core, ref, res):
  """For each base of the consensus, the base of the reference opposite
  to it ("" where the alignment has none)."""
  pos = res["locations"][0][0]
  out = []
  for n, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
    for _ in range(int(n)):
      if op in "=X":
        out.append(ref[pos])
        pos += 1
      elif op == "I":
        out.append("")
      else:
        pos += 1
  return out


def complete(core, n, candidates):
  """The segment: the terminus, the untranslated bases of the closest
  reference, the consensus with its ambiguous bases replaced, and the
  same at the right end. Returns (sequence, bases replaced, reference,
  identity of the consensus to it)."""
  ref, res = closest(core, candidates)
  start, end = res["locations"][0]
  opposite = reference_bases(core, ref, res)
  fixed, replaced = [], 0
  for base, other in zip(core, opposite):
    if base not in "ACGT":
      if not other or other not in "ACGT":
        sys.exit("segment %d: no reference base for %s" % (n, base))
      base, replaced = other, replaced + 1
    fixed.append(base)
  left = ref[:start]
  right = ref[end + 1:]
  seq = left + "".join(fixed) + right
  seq = uni12(n) + seq[12:] if left else uni12(n) + seq
  seq = seq[:-13] + UNI13_SITE if right else seq + UNI13_SITE
  return seq, replaced, ref, 1 - res["editDistance"] / len(core)


def longest_frame(seq):
  """The residues of the longest reading frame from an ATG to a stop."""
  best = 0
  for frame in range(3):
    aa = "".join(CODON.get(seq[i:i + 3], "X")
                 for i in range(frame, len(seq) - 2, 3))
    for part in aa.split("*")[:-1]:
      if "M" in part:
        best = max(best, len(part) - part.index("M"))
  return best


def irma_segments(directory, run):
  segments = []
  for n in range(1, 9):
    files = glob.glob(os.path.join(directory, "%s_%d.fa" % (run, n)))
    if len(files) != 1:
      sys.exit("%s: no consensus of segment %d" % (directory, n))
    segments.append("".join(s for _, s in read_fasta(files[0])))
  return segments


def fasta_segments(path):
  found = {}
  for header, seq in read_fasta(path):
    found[int(re.search(r"segment (\d)", header).group(1))] = seq
  return [found[n] for n in range(1, 9)]


def make_genome(label, source, root, refs):
  """[(sequence, replaced, identity)] of the segments, and the table
  rows of the checks."""
  path = os.path.join(root, source)
  if os.path.isdir(path):
    run = os.path.basename(os.path.dirname(path))
    cores = irma_segments(path, run)
    parts = [complete(c, n, refs[n]) for n, c in enumerate(cores, 1)]
  else:
    parts = [(s, 0, None, None) for s in fasta_segments(path)]
  rows = []
  for n, (seq, replaced, ref, identity) in enumerate(parts, 1):
    gene = GENES[n - 1]
    frame = longest_frame(seq)
    if frame < MIN_ORF.get(gene, 0):
      sys.exit("%s %s: the longest reading frame has %d residues"
               % (label, gene, frame))
    if any(b not in "ACGT" for b in seq):
      sys.exit("%s %s: an ambiguous base" % (label, gene))
    rows.append([label, n, gene, len(seq), frame, replaced,
                 "" if ref is None else "%.4f" % identity])
  return [p[0] for p in parts], rows


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  table, root, builtin = argv
  refs = references(builtin)
  outdir = os.path.join(root, "references", SET, "genomes")
  os.makedirs(outdir, exist_ok=True)
  checks = []
  for r in csv.DictReader(open(table), delimiter="\t"):
    out = os.path.join(outdir, r["label"] + ".fasta")
    segments, rows = make_genome(r["label"], r["source"], root, refs)
    with open(out, "w") as f:
      for n, seq in enumerate(segments, 1):
        f.write(">%s_%s segment %d\n%s\n" % (r["label"], GENES[n - 1], n, seq))
    checks += rows
    print("made", r["label"], flush=True)
  with open(os.path.join(outdir, "checks.tsv"), "w") as f:
    f.write("genome\tsegment\tgene\tlength\tlongest_frame\t"
            "bases_replaced\tidentity_to_reference\n")
    for row in checks:
      f.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
  main(sys.argv[1:])
