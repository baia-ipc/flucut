"""The identity of the reference flucut chose for each segment, and of
the closest reference of its set, to the genome the reads come from.

For each sample and each segment of its genome (<truth>/genome.fasta,
"segment <n>" in each header): the records of the reference set flucut
used (its JSON summary names the file and the type and gene of every
record) of the dataset's type and of the segment's gene are aligned to
the segment (global alignment, edlib), and the identity is
1 - edits / length of the segment. The closest record, and the record
flucut chose for that gene in the sample, are written with their
identity; chosen_is_closest says whether the chosen one is as close as
the closest.

Usage:
  python3 identity.py <samples.tsv> <flucut dir> <virus>

<samples.tsv>: sample and truth directory, tab-separated, no header;
<flucut dir>: the output of flucut of each sample, <flucut dir>/<sample>.
Output: a table (standard output), with a header.
"""

import json
import os
import re
import sys

import edlib

# the gene of each segment number, by type
GENES = {
    "A": {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA", 7: "M",
          8: "NS"},
    "B": {1: "PB1", 2: "PB2", 3: "PA", 4: "HA", 5: "NP", 6: "NA", 7: "M",
          8: "NS"},
}
# gene names of reference sets which differ from those above
GENE_NAMES = {"MP": "M"}
COLUMNS = ["sample", "segment", "gene", "accession", "closest_reference",
           "closest_identity", "chosen_reference", "chosen_identity",
           "chosen_is_closest"]


def read_fasta(path):
  """(first word of the header, header, sequence) of each record"""
  records = []
  with open(path) as f:
    for line in f:
      line = line.strip()
      if line.startswith(">"):
        records.append([line[1:].split()[0], line[1:], []])
      elif records:
        records[-1][2].append(line.upper())
  return [(name, header, "".join(s)) for name, header, s in records]


def gene_name(gene):
  return GENE_NAMES.get(gene, gene)


def identity(segment, reference):
  """1 - edits of a global alignment / length of the segment"""
  edits = edlib.align(segment, reference, mode="NW")["editDistance"]
  return 1 - edits / len(segment)


def reference_set(summary, virus):
  """gene -> {name: sequence} of the records of <virus> flucut used"""
  meta = {s["name"]: s for s in summary["references"]["sequences"]}
  genes = {}
  for name, _, seq in read_fasta(summary["references"]["file"]):
    m = meta.get(name)
    if m is not None and m["virus"] == virus:
      genes.setdefault(gene_name(m["gene"]), {})[name] = seq
  return genes


def chosen_references(summary):
  """gene -> the reference flucut placed the reads of that segment on"""
  chosen = {}
  for group in summary["groups"]:
    for segment in group["sample"]["segments"]:
      if segment.get("reference"):
        chosen[gene_name(segment["gene"])] = segment["reference"]
  return chosen


def sample_rows(sample, genome, summary, virus, cache):
  """the rows of one sample; <cache>: identities already computed"""
  references = reference_set(summary, virus)
  chosen = chosen_references(summary)
  rows = []
  for accession, header, seq in read_fasta(genome):
    found = re.search(r"segment (\d)", header)
    if not found:
      sys.exit(f"{genome}: {accession} does not say which segment it is")
    segment = int(found.group(1))
    gene = GENES[virus][segment]
    scores = []
    for name, ref in references.get(gene, {}).items():
      key = (seq, name)
      if key not in cache:
        cache[key] = identity(seq, ref)
      scores.append((cache[key], name))
    if not scores:
      sys.exit(f"{sample}: no reference of {gene} in the set")
    # (of equally close records, the last by name)
    best, best_name = max(scores)
    c = chosen.get(gene)
    c_identity = dict((n, i) for i, n in scores).get(c)
    rows.append([sample, str(segment), gene, accession, best_name,
                 "%.4f" % best, c or "NA",
                 "NA" if c_identity is None else "%.4f" % c_identity,
                 "NA" if c_identity is None else
                 ("yes" if c_identity >= best else "no")])
  return rows


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  samples, flucut_dir, virus = sys.argv[1:]
  cache = {}
  print("\t".join(COLUMNS))
  with open(samples) as f:
    for line in f:
      sample, truth = line.rstrip("\n").split("\t")[:2]
      with open(os.path.join(flucut_dir, sample,
                             "flucut_summary.json")) as s:
        summary = json.load(s)
      for row in sample_rows(sample, os.path.join(truth, "genome.fasta"),
                             summary, virus, cache):
        print("\t".join(row))


if __name__ == "__main__":
  main()
