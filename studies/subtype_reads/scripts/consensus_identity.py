"""How close is a reference set to the HA and the NA of each sample?

The HA and NA consensus sequences of each sample's IRMA run
(A_HA_*.fasta, A_NA_*.fasta in its `irma_dir`) are aligned to the
reference set with minimap2 (-x map-ont -c --secondary=no), and the
identity of the best alignment (by alignment score) is reported. The
consensus carries no read errors, so the identity measures the distance
between the sample and the closest record of the set.

Output (sorted): sample, gene, consensus, consensus_length, reference,
reference_subtype (the HA or NA subtype in the record's title), identity,
aligned (bases of the consensus aligned).

Usage:
  consensus_identity.py <dataset.yaml> <references.fasta> <workdir> \\
      <out.tsv>
"""

import os
import re
import subprocess
import sys

from studylib.dataset import Dataset
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

CONSENSUS = re.compile(r"A_(HA|NA)_\w+\.fasta$")


def consensus_files(dataset):
  """(sample, gene, path) of each HA and NA consensus."""
  for row in dataset.samples:
    irma = row.get("irma_dir", "")
    if not irma or not os.path.isdir(irma):
      continue
    for name in sorted(os.listdir(irma)):
      m = CONSENSUS.match(name)
      if m:
        yield row["sample"], m.group(1), os.path.join(irma, name)


def collect(files, out):
  """Write every consensus to one FASTA, named <sample>|<gene>|<title>;
  returns the length of each, by name."""
  lengths = {}
  with open(out, "w") as f:
    for sample, gene, path in files:
      (record,) = SeqIO.parse(path, "fasta")
      name = "%s|%s|%s" % (sample, gene, record.description)
      lengths[name] = len(record.seq)
      SeqIO.write(SeqRecord(record.seq, id=name, description=""), f,
                  "fasta-2line")
  return lengths


def record_subtypes(references):
  """The HA or NA subtype of each record of segment 4 or 6, from its
  title (e.g. "... segment 4 ... (H5N1)"), by name; "" for others."""
  subtypes = {}
  for record in SeqIO.parse(references, "fasta"):
    name, title = record.id, record.description
    found = re.findall(r"\((H\d+)(N\d+)\)", title)
    segment = re.search(r"segment (\d)", title)
    subtypes[name] = ""
    if found and segment and segment.group(1) == "4":
      subtypes[name] = found[-1][0]
    elif found and segment and segment.group(1) == "6":
      subtypes[name] = found[-1][1]
  return subtypes


def best_alignments(paf):
  """For each query: (score, reference, identity, bases aligned) of its
  alignment of highest score (the first of equal ones)."""
  best = {}
  with open(paf) as f:
    for line in f:
      c = line.rstrip("\n").split("\t")
      score = int(next((t[5:] for t in c[12:] if t.startswith("AS:i:")),
                       0))
      if c[0] in best and best[c[0]][0] >= score:
        continue
      best[c[0]] = (score, c[5], int(c[9]) / max(1, int(c[10])),
                    int(c[3]) - int(c[2]))
  return best


def main():
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  dataset = Dataset(sys.argv[1])
  references, workdir, out = sys.argv[2:]
  os.makedirs(workdir, exist_ok=True)
  query = os.path.join(workdir, "consensus.fasta")
  lengths = collect(consensus_files(dataset), query)
  paf = os.path.join(workdir, "consensus.paf")
  with open(paf, "w") as f:
    subprocess.run(["minimap2", "-c", "-x", "map-ont", "--secondary=no",
                    references, query], stdout=f,
                   stderr=subprocess.DEVNULL, check=True)
  subtypes = record_subtypes(references)
  best = best_alignments(paf)
  with open(out, "w") as f:
    f.write("sample\tgene\tconsensus\tconsensus_length\treference"
            "\treference_subtype\tidentity\taligned\n")
    for name, length in sorted(lengths.items()):
      sample, gene, consensus = name.split("|")
      if name in best:
        _, reference, identity, aligned = best[name]
        f.write("%s\t%s\t%s\t%d\t%s\t%s\t%.4f\t%d\n" % (
            sample, gene, consensus, length, reference,
            subtypes.get(reference, ""), identity, aligned))
      else:
        f.write("%s\t%s\t%s\t%d\t\t\t\t0\n" % (sample, gene, consensus,
                                               length))


if __name__ == "__main__":
  main()
