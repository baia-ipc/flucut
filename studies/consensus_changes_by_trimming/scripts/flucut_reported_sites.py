"""The internal priming sites flucut reports, at the examined positions.

For each run and each flucut arm given references (the resource
`trimmings`: a reference set of the dataset, or the isolate's own
records) the sites of flucut_summary.json (`all.internal_sites`, the
first base after the primer, reads per site) are put on the coordinates
of the isolate's record: the 32 bases of the reference after the site
(the probe flucut used) are located in the record (with the isolate's
own records, the positions are those of the record). For each examined
position (results/consensus_differences.tsv) the site of the same
segment which lies closest is written, with the distance and the index
of the position in the bases of the left primer (index 1 is its first
base; 0 or less lies in the tail upstream of it). Rows are sorted by
run and arm, then in the order of the examined positions.

Usage: python3 flucut_reported_sites.py results/consensus_differences.tsv
"""

import csv
import json
import re
import sys

import edlib

import trimmed_runs as tr
from Bio import SeqIO


def segment_number(header):
  m = re.search(r"segment (\d)", header)
  return int(m.group(1)) if m else None


def locate(probe, record):
  """1-based start of the probe in the record (None if not found)."""
  r = edlib.align(probe, record, mode="HW", k=8, task="locations")
  if r["editDistance"] < 0 or not r["locations"]:
    return None
  return r["locations"][0][0] + 1


def sites_on_isolate(run, config, references):
  """(segment, record accession, position, from, to, reads, total) of the
  sites of the summary, on the coordinates of the isolate's record."""
  d = json.load(open(f"{tr.run_dir(run)}/{config}/flucut_summary.json"))
  isolate = {segment_number(r.description): (r.id, str(r.seq).upper())
             for r in SeqIO.parse(tr.isolate_fasta(run), "fasta")}
  seg_of = {s["name"]: s["segment"] for s in d["references"]["sequences"]}
  refs = None
  if references:
    refs = {r.id: str(r.seq).upper()
            for r in SeqIO.parse(references, "fasta")}
  out = []
  for s in d["all"]["internal_sites"]:
    if s["end"] != "left" or s["reference"] not in seg_of:
      continue
    seg = seg_of[s["reference"]]
    acc, rec = isolate[seg]
    shift = {}
    for key in ("position", "from", "to"):
      if refs is None:
        shift[key] = s[key]
      else:
        probe = refs[s["reference"]][s[key] - 1:s[key] + 31]
        shift[key] = locate(probe, rec)
    if None in shift.values():
      continue
    out.append((seg, acc, shift["position"], shift["from"], shift["to"],
                s["reads"]))
  return out


def main():
  print("\t".join(["run", "flucut", "segment", "record", "position",
                   "site_reference_position", "site_from", "site_to",
                   "site_reads", "distance", "primer_index"]))
  examined = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")
              if r["type"] != "ins"]
  primer = len(next(iter(tr.left_primer().values())))
  configs = tr.flucut_arms()
  for run in tr.runs():
    for config in sorted(configs):
      sites = sites_on_isolate(run, config, configs[config])
      for e in examined:
        if e["run"] != run:
          continue
        p = int(e["position"])
        near = [s for s in sites if s[1] == e["record"]]
        if not near:
          continue
        # the largest site whose primer (the bases before the position
        # of the site, or before any position of its range) holds p
        near.sort(key=lambda s: (min(abs(p - (s[2] - primer)),
                                     abs(p - (s[2] - 1))), -s[5]))
        s = near[0]
        idx = p - (s[2] - primer) + 1
        dist = 0 if 1 <= idx <= primer else (idx if idx < 1 else idx - primer)
        print("\t".join(map(str, [run, config, e["segment"], e["record"], p,
                                  s[2], s[3], s[4], s[5], dist, idx])))


if __name__ == "__main__":
  sys.exit(main())
