# (c) 2026 Giorgio Gonnella
"""Choose built-in references that cover the influenza A lineages of
recent years.

flucut places the 32 bases next to a primer (a probe) on its built-in
references. A probe of a sample far from every reference of its segment
is not placed, and its read end stays unknown. This script chooses
references by a stated rule, so that the recent public segments of the
subtypes that circulate lie close to a reference:

  1. fetch: the public set. For each subtype of --subtypes and each
     segment, the segments of influenza A published from --from-year on
     (NCBI nuccore: --max records of a search of every length from the
     coding sequence up, and --max of a second search of the longer
     records, which may carry the termini), kept when they hold at
     least the coding sequence, have no ambiguous base and are natural
     isolates. They are written, with the queries and the date of the
     download, to one FASTA file per subtype in the output directory.

  2. select: the records to add. A public record is covered when its
     distance to a built-in record of the same segment (the edit
     distance of the public record aligned within the built-in one,
     over its length) is at most --max-distance. Only public records
     which begin and end with the conserved termini of the segments
     (one difference allowed) can be added, as every built-in
     reference must (see find_builtin_references.py). They are added
     greedily: each time the one which covers the most uncovered public
     records, until none covers any more. The added accessions are
     printed as groups of metadata/references.yaml, one per subtype.

Example commands:

  python3 -I scripts/cover_recent_lineages.py fetch \\
      --subtypes H1N1,H3N2,H5N1 --from-year 2023 \\
      --outdir ../references/recent_segments

  python3 -I scripts/cover_recent_lineages.py select \\
      --builtin ~/.cache/flucut/flu-a-references-v3.fasta \\
      --public ../references/recent_segments --max-distance 0.03

select needs the Python package edlib; fetch only the standard library.
"""

import argparse
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fetch_references import (  # noqa: E402
  SEGMENTS, efetch_fasta, esearch, log, parse_fasta)
from find_builtin_references import EXCLUDED, VIRUS  # noqa: E402

TERMINUS_5 = VIRUS["a"]["terminus_5"][0]
TERMINUS_3 = VIRUS["a"]["terminus_3"][0]
MIN_LENGTH = VIRUS["a"]["min_length"]
NUMBERS = VIRUS["a"]["numbers"]
BATCH = 200
# a record of the coding sequence alone is up to some 80 bases shorter
# than the complete segment
CDS_SHORTER = 100


def parse_args():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  sub = p.add_subparsers(dest="step", required=True)
  f = sub.add_parser("fetch", help="download the public set")
  f.add_argument("--subtypes", default="H1N1,H3N2,H5N1")
  f.add_argument("--from-year", type=int, default=2023)
  f.add_argument("--max", type=int, default=600,
                 help="records of each search")
  f.add_argument("--outdir", required=True)
  f.add_argument("--api-key", default="")
  s = sub.add_parser("select", help="choose the records to add")
  s.add_argument("--builtin", required=True,
                 help="FASTA of the built-in references of influenza A")
  s.add_argument("--public", required=True,
                 help="directory written by fetch")
  s.add_argument("--max-distance", type=float, default=0.03)
  s.add_argument("--threads", type=int, default=8)
  return p.parse_args()


def mismatches(a, b):
  return sum(x != y for x, y in zip(a, b))


def usable(header, seq, segment):
  """Whether a record is a natural segment with its coding sequence."""
  return (not any(w in header.lower() for w in EXCLUDED) and
          len(seq) >= MIN_LENGTH[segment] - CDS_SHORTER and
          not re.search(r"[^ACGT]", seq))


def end_to_end(seq, segment):
  """Whether a record holds the segment from terminus to terminus."""
  return (len(seq) >= MIN_LENGTH[segment] and
          mismatches(seq[:len(TERMINUS_5)], TERMINUS_5) <= 1 and
          mismatches(seq[-len(TERMINUS_3):], TERMINUS_3) <= 1)


def search(subtype, segment, low, args):
  """The usable records of one search, and its query."""
  term = ('txid11320[Organism:exp] AND %s[All Fields] AND '
          '"segment %d"[Title] AND %d:%d[SLEN] AND '
          '("%d/01/01"[PDAT] : "3000/12/31"[PDAT])'
          % (subtype, NUMBERS[segment], low, MIN_LENGTH[segment] + 600,
             args.from_year))
  uids = esearch(term, args.max, args.api_key)
  out = []
  for i in range(0, len(uids), BATCH):
    for header, seq in parse_fasta(efetch_fasta(uids[i:i + BATCH],
                                                args.api_key)):
      seq = seq.upper()
      if "(%s)" % subtype in header and usable(header, seq, segment):
        out.append((header, seq))
  return out, term, len(uids)


def fetch(args):
  os.makedirs(args.outdir, exist_ok=True)
  with open(os.path.join(args.outdir, "download.log"), "a") as logh:
    for subtype in args.subtypes.split(","):
      out, seen = [], set()
      for segment in SEGMENTS:
        for low, label in ((MIN_LENGTH[segment] - CDS_SHORTER, "all"),
                           (MIN_LENGTH[segment] + 20, "longer")):
          found, term, n = search(subtype, segment, low, args)
          new = [r for r in found if r[0] not in seen]
          seen.update(h for h, _ in new)
          out += new
          stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
          line = "%s %s %s %s: query: %s; %d records, %d kept" \
            % (stamp, subtype, segment, label, term, n, len(new))
          logh.write(line + "\n")
          log(line)
      with open(os.path.join(args.outdir, subtype + ".fasta"), "w") as h:
        for header, seq in out:
          h.write(">%s\n%s\n" % (header, seq))


def read_fasta(path):
  with open(path) as h:
    return [(hd, s.upper()) for hd, s in parse_fasta(h.read())]


def segment_of(header):
  m = re.search(r"segment (\d)", header)
  return int(m.group(1)) if m else None


def within(query, target, limit):
  """Whether <query>, aligned within <target>, differs from it in at
  most <limit> of its length."""
  import edlib
  r = edlib.align(query, target, mode="HW", task="distance",
                  k=int(limit * len(query)))
  return r["editDistance"] >= 0


def covered_by(job):
  """The indices of the records <public> within <limit> of <ref>."""
  ref, public, limit = job
  return [j for j, q in enumerate(public) if within(q, ref, limit)]


def select_group(public, builtin, segment, limit, pool):
  """The indices of <public> to add, and the number left uncovered."""
  seqs = [s for _, s in public]
  near_builtin = pool.map(covered_by, [(b, seqs, limit) for b in builtin])
  uncovered = set(range(len(seqs))) - {j for c in near_builtin for j in c}
  eligible = [i for i, s in enumerate(seqs) if end_to_end(s, segment)]
  covers = dict(zip(eligible, pool.map(
    covered_by, [(seqs[i], seqs, limit) for i in eligible])))
  chosen = []
  while uncovered and eligible:
    best = max(eligible,
               key=lambda i: (len(uncovered.intersection(covers[i])), -i))
    if not uncovered.intersection(covers[best]):
      break
    chosen.append(best)
    uncovered -= set(covers[best])
  return chosen, len(uncovered)


def select(args):
  builtin = read_fasta(args.builtin)
  with ProcessPoolExecutor(args.threads) as pool:
    for name in sorted(os.listdir(args.public)):
      if not name.endswith(".fasta"):
        continue
      subtype = name[:-len(".fasta")]
      public = read_fasta(os.path.join(args.public, name))
      added = []
      for segment in SEGMENTS:
        number = NUMBERS[segment]
        pub = [r for r in public if segment_of(r[0]) == number]
        ref = [s for h, s in builtin if segment_of(h) == number]
        chosen, left = select_group(pub, ref, segment, args.max_distance,
                                    pool)
        log("%s %s: %d public records, %d added, %d left uncovered" %
            (subtype, segment, len(pub), len(chosen), left))
        added += [pub[i][0].split()[0] for i in chosen]
      print("- group: published2023-%s" % subtype)
      print("  accessions: %s" % " ".join(added))


def main():
  args = parse_args()
  fetch(args) if args.step == "fetch" else select(args)


if __name__ == "__main__":
  main()
