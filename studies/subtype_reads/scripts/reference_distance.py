"""The scattered reads of a segment against the distance of its closest
reference.

A read is scattered when its probes vote for several subtypes at once;
flucut remarks a distant reference when the scattered reads are a large
share of the reads counted in the HA or the NA. Here the share of each
sample and gene (subtype_reads.tsv) is put beside the identity of the
sample's consensus to the closest record of the reference set
(consensus_identity.tsv):

- reference_distance.tsv: one row per sample and gene with both;
- reference_distance_by_identity.tsv: for each gene and band of
  identity (the bounds are the setting `identity_bands`), the segments,
  the median and the highest scattered share, and those flucut calls
  distant;
- reference_distance_by_share.tsv: for each gene and band of scattered
  share (the setting `scattered_bands`), the segments and the lowest and
  highest identity.

Usage:
  reference_distance.py <results dir> <identity bounds,...> \\
      <scattered bounds,...>
"""

import os
import sys

import tables_io as io

GENES = ["HA", "NA"]


def bands(bounds):
  """[(low, high)] from the sorted bounds, open at both ends."""
  edges = [float("-inf")] + bounds + [float("inf")]
  return list(zip(edges[:-1], edges[1:]))


def band_name(low, high):
  if low == float("-inf"):
    return "<%g" % high
  if high == float("inf"):
    return ">=%g" % low
  return "%g-%g" % (low, high)


def joined(results):
  identity = {(r["sample"], r["gene"]): r for r in
              io.load(os.path.join(results, "consensus_identity.tsv"))}
  rows = []
  for r in io.load(os.path.join(results, "subtype_reads.tsv")):
    c = identity.get((r["sample"], r["gene"]))
    if r["reads"] == "" or r["scattered_share"] == "" or not c or \
       not c["identity"]:
      continue
    rows.append({"sample": r["sample"], "gene": r["gene"],
                 "reads": r["reads"], "leading": r["leading"],
                 "scattered_reads": r["scattered_reads"],
                 "scattered_share": float(r["scattered_share"]),
                 "distant_reference": r["distant_reference"],
                 "consensus": c["consensus"], "reference": c["reference"],
                 "reference_subtype": c["reference_subtype"],
                 "identity": float(c["identity"])})
  return rows


def by_identity(rows, bounds):
  out = []
  for gene in GENES:
    for low, high in bands(bounds):
      values = [r for r in rows if r["gene"] == gene and
                low <= r["identity"] < high]
      shares = [r["scattered_share"] for r in values]
      out.append([gene, band_name(low, high), len(values),
                  "%.4f" % io.median(shares) if shares else "",
                  "%.4f" % max(shares) if shares else "",
                  sum(r["distant_reference"] == "1" for r in values)])
  return (["gene", "identity", "segments", "scattered_share_median",
           "scattered_share_max", "distant_reference"], out)


def by_share(rows, bounds):
  out = []
  for gene in GENES:
    for low, high in bands(bounds):
      values = [r["identity"] for r in rows if r["gene"] == gene and
                low <= r["scattered_share"] < high]
      out.append([gene, band_name(low, high), len(values),
                  "%.4f" % min(values) if values else "",
                  "%.4f" % max(values) if values else ""])
  return (["gene", "scattered_share", "segments", "identity_min",
           "identity_max"], out)


def numbers(text):
  return sorted(float(x) for x in text.split(",") if x)


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  results = sys.argv[1]
  rows = joined(results)
  columns = ["sample", "gene", "reads", "leading", "scattered_reads",
             "scattered_share", "distant_reference", "consensus",
             "reference", "reference_subtype", "identity"]
  io.write(os.path.join(results, "reference_distance.tsv"), columns,
           [[r[c] if not isinstance(r[c], float) else "%.4f" % r[c]
             for c in columns] for r in rows])
  io.write(os.path.join(results, "reference_distance_by_identity.tsv"),
           *by_identity(rows, numbers(sys.argv[2])), sort=False)
  io.write(os.path.join(results, "reference_distance_by_share.tsv"),
           *by_share(rows, numbers(sys.argv[3])), sort=False)


if __name__ == "__main__":
  main()
