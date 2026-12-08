#!/usr/bin/env python3
"""The truth of the samples: the full genome of each of the 11 genomes
and, in genomes.tsv, its deletion and DI-specific substitutions.

Usage:
  make_truth.py <nanopore genomes dir> <consensus dir> <outdir>

<nanopore genomes dir> is references/simulated_nanopore_di_mixtures/genomes
(influenza A: the full genomes and genomes.tsv are copied from it);
<consensus dir> is the consensus each DIPScan simulation started from
(dipscan_analysis, simulations/data/consensus). The three B/Victoria
genomes are not in the first: their deletion and substitutions are the
seeded draws of DIPScan's scripts, as in
../simulated_nanopore_di_mixtures/make_genomes.py, made on the
consensus, whose 12 and 13 end bases are masked and left masked (the
scoring leaves the ends out).

Writes <outdir>/<genome>.full.fasta (headers "<name> segment <n>", n the
segment number of the DIPScan reference: PB2 1, PB1 2, PA 3, ...) and
<outdir>/genomes.tsv with the columns of the nanopore table plus
`segment` named by its gene (all positions 1-based, on the full
segment).
"""

import csv
import importlib.util
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, "..", "dipscan_simulated_mixtures",
                      "deletions.tsv")
NANOPORE = os.path.join(HERE, "..", "simulated_nanopore_di_mixtures",
                        "make_genomes.py")


def load_draws():
  spec = importlib.util.spec_from_file_location("make_genomes", NANOPORE)
  module = importlib.util.module_from_spec(spec)
  spec.loader.exec_module(module)
  return module


def b_genome(mg, gid, exp, cons_dir, outdir):
  """The row of genomes.tsv of a B genome; writes its full genome."""
  records = mg.read_fasta(os.path.join(cons_dir, f"{gid}.fasta"))
  segment, start, end, di_seq, positions = mg.dipscan_draws(gid, records)
  assert segment in exp["segment"], (gid, segment)
  assert len(positions) == int(exp["substitutions"]), gid
  number = mg.SEGMENTS.index(segment) + 1
  seqs = {}
  for h, s in records:
    n = next(i + 1 for i, g in enumerate(mg.SEGMENTS)
             if h.endswith(f"_{g}"))
    seqs[n] = (h.split()[-1], s)
  full = seqs[number][1]
  subs = []
  for p in sorted(positions):
    q = p if p < start else p + (end - start + 1)
    if 12 <= q < len(full) - 13:
      subs.append((q + 1, full[q], di_seq[p]))
  with open(os.path.join(outdir, f"{gid}.full.fasta"), "w") as f:
    for n in range(1, 9):
      f.write(f">{gid}_{seqs[n][0]} segment {n}\n{seqs[n][1]}\n")
  return {"genome": gid, "subtype": exp["subtype"], "segment": segment,
          "segment_number": number, "length": len(full),
          "deletion": f"{start + 1}-{end + 1}",
          "deletion_length": end - start + 1,
          "dipscan_positions": exp["positions"],
          "dipscan_coordinates": exp["coordinates"],
          "second_deletion": "",
          "substitutions": ";".join(f"{p}:{a}>{b}" for p, a, b in subs)}


def main():
  nano, cons_dir, outdir = sys.argv[1:4]
  os.makedirs(outdir, exist_ok=True)
  mg = load_draws()
  with open(SOURCE) as f:
    expected = {r["genome"]: r for r in csv.DictReader(
        (x for x in f if not x.startswith("#")), delimiter="\t")
        if r["coordinates"] == "reference"}
  with open(os.path.join(nano, "genomes.tsv")) as f:
    nano_rows = {r["genome"]: r for r in csv.DictReader(f, delimiter="\t")}
  rows = []
  for gid, exp in sorted(expected.items()):
    if gid in nano_rows:
      row = dict(nano_rows[gid])
      row["second_deletion"] = ""
      shutil.copy(os.path.join(nano, f"{gid}.full.fasta"), outdir)
    else:
      row = b_genome(mg, gid, exp, cons_dir, outdir)
    rows.append(row)
  fields = ["genome", "subtype", "segment", "segment_number", "length",
            "deletion", "deletion_length", "dipscan_positions",
            "dipscan_coordinates", "second_deletion", "substitutions"]
  with open(os.path.join(outdir, "genomes.tsv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t",
                       lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
  for r in rows:
    print("\t".join(str(r[k]) for k in fields[:8]))


if __name__ == "__main__":
  main()
