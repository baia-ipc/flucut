#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""What an arm changes in the residues and the markers, counted by group.

  count_residues.py --samples <samples.tsv> --groups <label=value> ...
      --arm <arm> --support <support_changes.tsv> --events <events.tsv>
      --out <dir>

The inputs are those of count_events.py. Writes to <dir>:

  deletions_codons.tsv           each codon whose residue changes to another
                                 residue or from a stop codon, with its
                                 distance from the ends of the protein
  deletions_codons_by_gene.tsv   the codons, samples, codons within END
                                 residues of an end of the protein (the three
                                 polymerases) and codons by their place
                                 relative to the deleted regions, by group
                                 and gene
  deletions_substitutions.tsv    the substituted bases: the share of the arm's
                                 base among the reads of each assembly
  deletions_markers.tsv          each marker by what the two consensus
                                 sequences read: only the arm, only the raw
                                 reads, both with another value, both the same,
                                 neither; and whether the raw consensus of the
                                 segment lacks a deleted region or an end
  deletions_markers_by_group.tsv the same counted by group and marker
"""

import argparse
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

from arm_tables import arm_rows, group_of, read_samples, write
from count_events import changed_positions, location, region_spans, tsv
from deletion_events import POLYMERASES

END = 150            # residues: within this of an end of the protein
AMBIGUITY = 0.20     # IRMA's threshold for an ambiguity code
CODON_COLUMNS = ["group", "sample_id", "segment", "gene", "residue",
                 "aa_before", "aa_after", "effect", "where", "location"]


def where(gene, residue):
  """5' end, 3' end or middle of the protein (the polymerases; others
  are not placed)."""
  m = re.match(r"\d+", residue or "")
  if gene not in POLYMERASES or not m:
    return "not placed"
  n = int(m.group())
  if n <= END:
    return "first residues"
  return "last residues" if n > POLYMERASES[gene][0] - END else "middle"


def codons(rows):
  """One row for each codon (sample, segment, residue) whose residue
  changes to another one or from a stop codon."""
  seen = {}
  for r in rows:
    if r["effect"] in ("missense", "nonsense"):
      k = (r["sample_id"], r["segment"], r["residue"])
      seen.setdefault(k, r | {"where": where(r["gene"], r["residue"])})
  return list(seen.values())


def codon_counts(rows):
  per = defaultdict(list)
  for r in rows:
    per[(r["group"], r["gene"])].append(r)
  return [{"group": g, "gene": gene, "codons": len(c),
           "samples": len({r["sample_id"] for r in c}),
           "within the end residues":
           sum(r["where"] in ("first residues", "last residues") for r in c),
           "next to a deleted region":
           sum(r["location"] == "next to a deleted region" for r in c),
           "elsewhere in a segment with a deleted region":
           sum(r["location"].startswith("elsewhere") for r in c),
           "in a segment without a deleted region":
           sum(r["location"].startswith("segment without") for r in c)}
          for (g, gene), c in sorted(per.items())]


def substitutions(rows):
  """Per group: the substituted bases and the median share of the arm's
  base among the reads of the raw and of the arm assembly."""
  per = defaultdict(list)
  for r in rows:
    if r["kind"] == "substitution" and r["share_before_call_after"]:
      per[r["group"]].append(r)
  out = []
  for group, c in sorted(per.items()):
    raw = [float(r["share_before_call_after"]) for r in c]
    arm = [float(r["share_after_call_after"]) for r in c]
    out.append({"group": group, "substitutions": len(c),
                "samples": len({r["sample_id"] for r in c}),
                "median share in the raw reads": statistics.median(raw),
                "median share in the arm reads": statistics.median(arm),
                f"below {AMBIGUITY}": sum(s < AMBIGUITY for s in raw)})
  return out


def category(row):
  before, after = row["status_before"] == "ok", row["status_after"] == "ok"
  if after and not before:
    return "only the arm reads it"
  if before and not after:
    return "only the raw consensus reads it"
  if before and after:
    return "both, other value" if row["value_changed"] == "yes" \
        else "both, same value"
  return "neither reads it"


def markers(samples, arm, groups, spans):
  rows = []
  for sample, directory, _ in samples:
    for r in arm_rows(directory, arm, "markers.tsv") or []:
      lacks = (sample, r["segment"]) in spans
      rows.append({"group": groups[sample], "sample_id": sample,
                   "marker": r["marker"], "segment": r["segment"],
                   "category": category(r), "value_before": r["value_before"],
                   "value_after": r["value_after"],
                   "segment_lacks_region": "yes" if lacks else "no"})
  return rows


def marker_counts(rows):
  c = Counter((r["group"], r["marker"], r["category"],
               r["segment_lacks_region"]) for r in rows)
  return [{"group": g, "marker": m, "category": cat,
           "segment lacks a deleted region": s, "samples": n}
          for (g, m, cat, s), n in sorted(c.items())]


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--groups", nargs="+", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--support", required=True)
  ap.add_argument("--events", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  samples = read_samples(args.samples)
  groups = group_of(samples, args.groups)
  samples = [s for s in samples if s[0] in groups]
  # the segments whose raw consensus lacks bases the arm has: a deleted
  # region, or the end of the segment
  spans = region_spans([e for e in tsv(args.events) if e["side"] == "arm"],
                       ("deleted region", "end"))
  rows = changed_positions(samples, args.arm, args.support)
  every = region_spans([e for e in tsv(args.events)])
  for r in rows:
    r["group"] = groups[r["sample_id"]]
    r["location"] = location(r, every)
  os.makedirs(args.out, exist_ok=True)
  out = lambda name: os.path.join(args.out, name)
  cod = codons(rows)
  write(out("deletions_codons.tsv"), cod, CODON_COLUMNS)
  write(out("deletions_codons_by_gene.tsv"), codon_counts(cod),
        ["group", "gene", "codons", "samples", "within the end residues",
         "next to a deleted region",
         "elsewhere in a segment with a deleted region",
         "in a segment without a deleted region"])
  sub = substitutions(rows)
  write(out("deletions_substitutions.tsv"), sub,
        list(sub[0]) if sub else ["group"])
  mk = markers(samples, args.arm, groups, spans)
  write(out("deletions_markers.tsv"), mk,
        ["group", "sample_id", "marker", "segment", "category",
         "value_before", "value_after", "segment_lacks_region"])
  write(out("deletions_markers_by_group.tsv"), marker_counts(mk),
        ["group", "marker", "category", "segment lacks a deleted region",
         "samples"])
  print(f"{len(cod)} codons, {len(mk)} marker rows", file=sys.stderr)


if __name__ == "__main__":
  main()
