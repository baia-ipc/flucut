#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The positions where one consensus has a base (or an ambiguity code)
and the other N, which the tables of changes do not list (they are
positions without enough reads on one side, class low_depth), for the
default run and each arm.

  support_changes.py --samples <samples.tsv> --pairs <name> ...
      --numbering <fasta> --out <file> [--dataset <dataset.yaml>]

<samples.tsv> has the columns sample, raw, irma (the IRMA runs of the raw
reads and of the default run, the arms in the directories of the same name
with `flucut-<arm>` in place of `flucut-default`), classifier_dir (the
classification of the sample; empty for paired reads) and references_path
(the references chosen from the reads, references.fasta with its .json
beside it; used when there is no classification), tab-separated, without a
header. A pair is `trimming` (the default run) or the name of an arm.
Writes <file>: a row for each position (kind support_lost: a base or an
ambiguity code before and N after), as the tables of changes give them,
with the pair. The positions that are N before and a base after (reads
the trimmed run placed) are not listed.
"""

import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "..", "eval-tools",
                             "sample-runner")]

from sample_runner import coding  # noqa: E402
from sample_runner import consensus_pairs as cp  # noqa: E402
from sample_runner.consensus_rows import Side, position_row  # noqa: E402
from sample_runner.numbering import NumberingSet  # noqa: E402
from sample_runner.settings import long_indel_limits  # noqa: E402

from attribute_changes import KEEP  # noqa: E402

SUPPORT = ("support_lost",)


def arm_irma(path, pair):
  """The IRMA run of <pair>: the default run's directory renamed."""
  if pair == "trimming":
    return path
  return path.replace("flucut-default", "flucut-" + pair)


def load_references(path, numbering):
  """The reference of each segment, as the tables of changes read the
  codons on."""
  if path.endswith(".json"):
    fasta, names, sites = coding.chosen_references(path)
    if not os.path.exists(fasta):
      fasta = os.path.join(os.path.dirname(path), "references.fasta")
  else:
    fasta, names, sites = coding.chosen_from_choice(path)
  return coding.load_references(fasta, names, sites, [], numbering)


def positions(raw, other, pair, sample, references,
              long_indel=cp.LONG_INDEL):
  """The rows of the positions of one pair that are a base on one side
  and N on the other."""
  run_a, run_b = cp.IrmaRun(raw), cp.IrmaRun(other)
  if not run_a.exists() or not run_b.exists():
    return None
  rows = []
  for n in cp.GENES:
    a = Side(run_a, n, [], references.get(n))
    b = Side(run_b, n, [], references.get(n))
    if not (a.plain and b.plain and a.amended and b.amended) \
        or a.name != b.name:
      continue
    diffs = cp.compare_segment(
        a.plain, "".join(a.amended[i] for i in sorted(a.amended)),
        b.plain, "".join(b.amended[i] for i in sorted(b.amended)),
        long_indel)
    for d in diffs:
      d["class"] = cp.classify(d, None, None)
    for d in diffs:
      if d["kind"] in SUPPORT:
        rows.append({"sample_id": sample, "pair": pair}
                    | position_row(d, a, b, n, diffs, {}, reads=False))
  return rows


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--pairs", nargs="+", required=True)
  ap.add_argument("--numbering", required=True)
  ap.add_argument("--out", required=True)
  ap.add_argument("--dataset", help="the dataset file: its long_indel "
                  "limits of the arms (default: the same for every pair)")
  args = ap.parse_args()
  limits = long_indel_limits(args.dataset) if args.dataset else {}
  numbering = NumberingSet(args.numbering)
  columns = ["sample_id", "pair"] + [c for c in KEEP if c != "sample_id"]
  out = []
  with open(args.samples, newline="") as handle:
    for sample, raw, irma, classifier, chosen in csv.reader(
        handle, delimiter="\t"):
      references = load_references(
          classifier + "/classifier_summary.json" if classifier else chosen,
          numbering)
      for pair in args.pairs:
        got = positions(raw, arm_irma(irma, pair), pair, sample,
                        references, limits.get(pair, cp.LONG_INDEL))
        if got is None:
          print(f"{sample} {pair}: an IRMA run is missing", file=sys.stderr)
          continue
        out += got
  with open(args.out, "w", newline="") as handle:
    w = csv.DictWriter(handle, columns, delimiter="\t",
                       extrasaction="ignore")
    w.writeheader()
    w.writerows(out)


if __name__ == "__main__":
  main()
