"""The references flucut chose for the first read file of a sample (one per
segment), from its JSON summary and the reference file it names, written
as FASTA with the gene as the name: ">PB2 PX491242.1".

Usage: python chosen_references.py <flucut_summary.json>
"""
import json
import sys


def main(path):
  d = json.load(open(path))
  group = sorted(d["groups"], key=lambda g: g["name"])[0]
  wanted = {x["reference"]: x["gene"] for x in group["sample"]["segments"]}
  seqs, name = {}, None
  for line in open(d["references"]["file"]):
    if line.startswith(">"):
      name = line[1:].split()[0]
      seqs[name] = []
    elif name in wanted:
      seqs[name].append(line.strip())
  for ref, gene in sorted(wanted.items(), key=lambda x: x[1]):
    print(">%s %s\n%s" % (gene, ref, "".join(seqs[ref])))


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
