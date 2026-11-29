# (c) 2026 Giorgio Gonnella
"""The best alignment of each read against a reference panel.

Reads a PAF (minimap2 -c, one line per alignment) and keeps, for each
read, the alignment with the highest alignment score (tag AS); ties go
to the longer alignment. The segment, gene and subtype of the reference
come from records.tsv of split_panel.py.

Identity is matching bases over alignment columns (PAF columns 10 and
11); the share of the read aligned is the aligned read length over the
read length (columns 2 to 4).

Usage:
  best_match.py <records.tsv> <paf> <out.tsv>

Output columns: read, reference, gene, subtype, identity, read_share,
read_length, aligned.
"""

import csv
import sys


def panel(path):
  with open(path) as f:
    return {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}


def score(fields):
  for tag in fields[12:]:
    if tag.startswith("AS:i:"):
      return int(tag[5:])
  return 0


def best(paf):
  """read -> the fields of its best alignment."""
  kept = {}
  with open(paf) as f:
    for line in f:
      fields = line.rstrip("\n").split("\t")
      key = (score(fields), int(fields[10]))
      name = fields[0]
      if name not in kept or key > kept[name][0]:
        kept[name] = (key, fields)
  return {name: fields for name, (key, fields) in kept.items()}


def main(records, paf, out):
  refs = panel(records)
  with open(out, "w") as f:
    f.write("read\treference\tgene\tsubtype\tidentity\tread_share"
            "\tread_length\taligned\n")
    for name, fields in sorted(best(paf).items()):
      ref = refs.get(fields[5].split()[0], {})
      identity = int(fields[9]) / max(1, int(fields[10]))
      length = int(fields[1])
      aligned = int(fields[3]) - int(fields[2])
      f.write("%s\t%s\t%s\t%s\t%.4f\t%.4f\t%d\t%d\n" % (
          name, fields[5].split()[0], ref.get("gene", ""),
          ref.get("subtype", ""), identity, aligned / max(1, length),
          length, aligned))


if __name__ == "__main__":
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3])
