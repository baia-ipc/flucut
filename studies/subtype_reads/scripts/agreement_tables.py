"""Tables of the agreement of the probes within a read, by segment and
reference (read_agreement.tsv), for the simulated samples.

The statistic of a segment is the excess of reads agreeing on a
reference other than the leading one: the reads with several voting
probes which all vote for it, minus those expected if the probes voted
independently of their read (the largest excess among the other
references). A mix is detected in a segment if its statistic is above
the highest one of the samples of one strain of its series.

- agreement_single.tsv: the statistic in the samples of one strain, by
  series and segment;
- agreement_detected.tsv: for each pair of strains, minor share and
  segment, the samples in which the mix is detected;
- agreement_lowest.tsv: for each pair and segment, the lowest minor
  share detected in every sample ("-": none).

Usage:
  agreement_tables.py <results dir>
"""

import collections
import os
import sys

import simulated_samples
import tables_io as io

SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS"]


def load(results):
  """(excess, agreeing, reads) of each sample, by (series, genome,
  minor genome, minor share) and segment number."""
  samples = {r["sample"]: r for r in io.load(os.path.join(results,
                                                           "samples.tsv"))}
  refs = collections.defaultdict(list)
  for r in io.load(os.path.join(results, "read_agreement.tsv")):
    refs[(r["sample"], int(r["segment"]))].append(r)
  stats = collections.defaultdict(lambda: collections.defaultdict(list))
  for (sample, segment), rows in refs.items():
    s = samples[sample]
    if not simulated_samples.is_simulated(s) or len(rows) < 2:
      continue
    minor = s["minor_genome"] if simulated_samples.has_minor(s) else "none"
    key = (s.get("series") or "all", s["genome"], minor,
           float(s["minor_share"]) if minor != "none" else 0.0)
    lead = max(rows, key=lambda r: int(r["votes"]))
    excess, agreeing = max(
        (int(r["agreeing"]) - float(r["expected"]), int(r["agreeing"]))
        for r in rows if r is not lead)
    stats[key][segment].append((excess, agreeing, int(rows[0]["reads"])))
  return stats


def thresholds(stats):
  """The highest statistic of the samples of one strain, by series and
  segment."""
  highest = collections.defaultdict(lambda: float("-inf"))
  for (series, _, minor, _), segments in stats.items():
    if minor == "none":
      for s, values in segments.items():
        highest[(series, s)] = max([highest[(series, s)]] +
                                   [v[0] for v in values])
  return highest


def single(stats):
  out = []
  for series in sorted({k[0] for k in stats}):
    for s in range(1, 9):
      values = [v for (ser, _, minor, _), segments in stats.items()
                if ser == series and minor == "none" for v in segments[s]]
      if not values:
        continue
      out.append([series, SEGMENTS[s - 1], len(values),
                  io.median(v[2] for v in values),
                  max(v[1] for v in values),
                  "%.1f" % max(v[0] for v in values)])
  return (["series", "segment", "samples", "reads_median",
           "most_agreeing_other_reference", "highest_excess"], out)


def mixes(stats):
  return sorted({k for k in stats if k[2] != "none"},
                key=lambda k: k[:3] + (-k[3],))


def detected(stats):
  highest = thresholds(stats)
  out = []
  for key in mixes(stats):
    row = list(key[:3]) + [io.percent(key[3])]
    for s in range(1, 9):
      values = stats[key][s]
      row.append("%d/%d" % (sum(v[0] > highest[(key[0], s)]
                                for v in values), len(values)))
    out.append(row)
  return (["series", "genome", "minor_genome", "minor_share"] + SEGMENTS,
          out)


def lowest(stats):
  highest = thresholds(stats)
  pairs = sorted({k[:3] for k in mixes(stats)})
  out = []
  for pair in pairs:
    shares = sorted((k[3] for k in stats if k[:3] == pair), reverse=True)
    row = list(pair)
    for s in range(1, 9):
      found = "-"
      for share in shares:
        values = stats[pair + (share,)][s]
        if not values or not all(v[0] > highest[(pair[0], s)]
                                 for v in values):
          break
        found = io.percent(share)
      row.append(found)
    out.append(row)
  return (["series", "genome", "minor_genome"] + SEGMENTS, out)


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  results = sys.argv[1]
  stats = load(results)
  if not stats:
    print("no simulated sample: no agreement tables", file=sys.stderr)
    return
  io.write(os.path.join(results, "agreement_single.tsv"), *single(stats))
  io.write(os.path.join(results, "agreement_detected.tsv"),
           *detected(stats), sort=False)
  io.write(os.path.join(results, "agreement_lowest.tsv"), *lowest(stats))


if __name__ == "__main__":
  main()
