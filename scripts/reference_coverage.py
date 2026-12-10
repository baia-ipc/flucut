# (c) 2026 Giorgio Gonnella
"""How close recent public segments of influenza A lie to a reference set.

For each subtype of a directory of public segments (the FASTA files that
cover_recent_lineages.py fetch writes) and each segment, a random sample
of the public records is compared with one or more reference sets: the
distance of a record to a set is the smallest edit distance, over the
references of the same segment, of the record aligned within the
reference, as a fraction of the record's length (as in
cover_recent_lineages.py). A distance above --max-distance is written
as "NA".

Output (tab-separated, one row per record and set):

  subtype, segment, record, set, references, distance

Usage:

  REFS=../references
  python3 -I scripts/reference_coverage.py --public $REFS/recent_segments \\
      --set builtin=~/.cache/flucut/flu-ab-references-v5-v1.fasta \\
      --set irma_panel=$REFS/irma_seed_panel/irma-flu-references.fasta \\
      --sample 300 --output coverage.tsv

Reference sets with influenza B records are used as they are: the
segments of a public record are compared with the references of the
same segment number, and a B reference is far from every A record, so it
never gives the smallest distance. Needs the Python package edlib.
"""

import argparse
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cover_recent_lineages import read_fasta, segment_of  # noqa: E402


def parse_args():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  p.add_argument("--public", required=True, help="directory of FASTA files")
  p.add_argument("--set", action="append", required=True, metavar="NAME=FASTA")
  p.add_argument("--sample", type=int, default=300,
                 help="records per subtype and segment")
  p.add_argument("--max-distance", type=float, default=0.10)
  p.add_argument("--threads", type=int, default=4)
  p.add_argument("--seed", type=int, default=1)
  p.add_argument("--output", required=True)
  return p.parse_args()


def distance(job):
  """Smallest relative distance of a record to the references, or None."""
  query, refs, limit = job
  import edlib
  best = None
  for ref in refs:
    k = int(limit * len(query)) if best is None else best
    r = edlib.align(query, ref, mode="HW", task="distance", k=k)
    if r["editDistance"] >= 0 and (best is None or r["editDistance"] < best):
      best = r["editDistance"]
  return None if best is None else best / len(query)


def by_segment(path):
  out = {}
  for header, seq in read_fasta(path):
    out.setdefault(segment_of(header), []).append(seq)
  return out


def main():
  args = parse_args()
  sets = {}
  for item in args.set:
    name, path = item.split("=", 1)
    sets[name] = by_segment(os.path.expanduser(path))
  rng = random.Random(args.seed)
  with ProcessPoolExecutor(args.threads) as pool, open(args.output, "w") as out:
    out.write("subtype\tsegment\trecord\tset\treferences\tdistance\n")
    for name in sorted(os.listdir(args.public)):
      if not name.endswith(".fasta"):
        continue
      subtype = name[:-len(".fasta")]
      records = {}
      for header, seq in read_fasta(os.path.join(args.public, name)):
        records.setdefault(segment_of(header), []).append((header, seq))
      for segment in sorted(s for s in records if s):
        pub = records[segment]
        pub = rng.sample(pub, min(args.sample, len(pub)))
        for set_name, refs in sets.items():
          ref = refs.get(segment, [])
          dist = list(pool.map(
            distance, [(s, ref, args.max_distance) for _, s in pub],
            chunksize=8))
          for (header, _), d in zip(pub, dist):
            out.write("%s\t%d\t%s\t%s\t%d\t%s\n" % (
              subtype, segment, header.split()[0], set_name, len(ref),
              "NA" if d is None else "%.4f" % d))
          out.flush()
          print("%s segment %d %s: done" % (subtype, segment, set_name),
                file=sys.stderr)


if __name__ == "__main__":
  main()
