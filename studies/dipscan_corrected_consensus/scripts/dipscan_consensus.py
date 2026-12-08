#!/usr/bin/env python3
"""The consensus of the arm "dipscan": the IRMA consensus of the raw reads
with the segments DIPScan corrected in place of the IRMA segments.

Usage:
  dipscan_consensus.py <irma_before consensus dir> <DIPScan consensus.fasta>
      <output consensus dir> <segments table>

<DIPScan consensus.fasta> is All_Consensus_DImasked.fasta of DIPScan
(06_new_consensus), which holds the corrected segments only, named
"<sample> <reference record name>". Writes <output dir>/<sample>.fasta for
every sample of the first folder, and a table with one line per sample and
segment DIPScan gave (sample, segment, length before and after, N before
and after).
"""

import csv
import os
import sys

from fasta_io import read_fasta, write_fasta


def corrected_by_sample(path):
  """sample -> {record name: sequence} of DIPScan's output (none if the
  file is missing: DIPScan corrected nothing or did not run)."""
  out = {}
  if not os.path.exists(path):
    return out
  for name, seq in read_fasta(path):
    sample, segment = name.split(None, 1)
    out.setdefault(sample, {})[f"{sample} {segment.split()[0]}"] = seq
  return out


def merge(before, corrected):
  """The records of a sample with the corrected ones in place: the
  merged records, and (name, before, after) of each one replaced."""
  merged, replaced = [], []
  for name, seq in before:
    if name in corrected:
      merged.append((name, corrected[name]))
      replaced.append((name, seq, corrected[name]))
    else:
      merged.append((name, seq))
  return merged, replaced


def main():
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  before_dir, dipscan, out_dir, table = sys.argv[1:]
  corrected = corrected_by_sample(dipscan)
  os.makedirs(out_dir, exist_ok=True)
  rows = []
  for file in sorted(os.listdir(before_dir)):
    sample = file[:-len(".fasta")]
    merged, replaced = merge(read_fasta(f"{before_dir}/{file}"),
                             corrected.get(sample, {}))
    with open(f"{out_dir}/{sample}.fasta", "w") as f:
      write_fasta(merged, f)
    for name, old, new in replaced:
      rows.append({"sample": sample, "segment": name.split(None, 1)[1],
                   "length_before": len(old), "length_after": len(new),
                   "n_before": old.count("N"), "n_after": new.count("N")})
  with open(table, "w") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=[
        "sample", "segment", "length_before", "length_after", "n_before",
        "n_after"])
    w.writeheader()
    w.writerows(rows)
  print(f"{len(rows)} segments corrected by DIPScan in "
        f"{len({r['sample'] for r in rows})} samples")


if __name__ == "__main__":
  main()
