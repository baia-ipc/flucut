"""How far each simulated segment is from the built-in references.

Each segment of each genome is aligned to the references with minimap2
(-x asm20, secondary alignments kept), and the reference with the
highest identity is reported: identity = (alignment columns - edit
distance NM) / alignment columns, over the aligned part.

Usage: genome_identity.py <references.fasta> <label>=<genome.fasta>...
Output: a TSV table on the standard output: genome, segment number,
segment accession, closest reference, its description, identity,
aligned bases of the segment, segment length.
"""

import re
import subprocess
import sys


def headers(path):
  """The description of each record of a FASTA file, by its name."""
  out = {}
  with open(path) as f:
    for line in f:
      if line.startswith(">"):
        name, _, desc = line[1:].strip().partition(" ")
        out[name] = desc
  return out


def main():
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  refs = sys.argv[1]
  ref_desc = headers(refs)
  print("genome\tsegment\taccession\tclosest_reference\treference\t"
        "identity\taligned\tlength")
  for item in sys.argv[2:]:
    label, _, genome = item.partition("=")
    segs = headers(genome)
    paf = subprocess.run(
        ["minimap2", "-c", "--secondary=yes", "-N", "50", "-x", "asm20",
         refs, genome], capture_output=True, text=True, check=True).stdout
    best = {}
    for line in paf.splitlines():
      f = line.split("\t")
      cols = int(f[10])
      nm = next(int(t[5:]) for t in f[12:] if t.startswith("NM:i:"))
      identity = (cols - nm) / cols
      key = (identity, int(f[3]) - int(f[2]), f[5])
      if f[0] not in best or key > best[f[0]][0]:
        best[f[0]] = (key, int(f[1]))
    rows = []
    for name, desc in segs.items():
      m = re.search(r"segment (\d)", desc)
      number = int(m.group(1)) if m else 0
      if name in best:
        (identity, aligned, ref), length = best[name]
        rows.append((number, name, ref, ref_desc.get(ref, ""),
                     "%.3f" % identity, aligned, length))
      else:
        rows.append((number, name, "none", "", "NA", 0, 0))
    for r in sorted(rows):
      print("%s\t%d\t%s\t%s\t%s\t%s\t%d\t%d" % ((label,) + r))


if __name__ == "__main__":
  main()
