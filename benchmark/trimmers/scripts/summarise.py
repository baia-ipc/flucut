"""The results over the seeds: median, lowest and highest value.

Reads, in <results dir>:
  reads.tsv        read-simulation score-reads of every trimming (run.sh score)
  consensus.tsv    read-simulation score-consensus of every IRMA run (run.sh
                   consensus), by segment
  error_rates.tsv  flucut on the error series (run.sh errors)
and timings/measurements.tsv (run.sh timings), and writes, sorted:
  reads_summary.tsv      condition, config, seeds, and for each measure
                         its median, lowest and highest value over the
                         seeds (<measure>, <measure>_min, <measure>_max)
  consensus_summary.tsv  the same for the consensus (amended and
                         majority), summed over the eight segments: bases
                         missing at the ends, bases beyond the ends,
                         differences inside, ambiguous bases, N, and the
                         codon of the internal priming site in each seed
  error_summary.tsv      the same for the error series
  timings_summary.tsv    set, config, the measurements not disturbed
                         (rounds) and those disturbed, and the median,
                         lowest and highest wall time, CPU time and peak
                         memory of the rounds not disturbed

"misplaced" is the measure of the tuning (choose_tuned.py): template
bases removed and lost, and primer, flank and internal-site bases kept;
"template_out" the template bases removed and lost; "errors" in the
consensus the bases beyond the ends and the differences inside.

Usage: summarise.py <results dir>
"""

import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import configs  # noqa: E402

READ_MEASURES = ["reads_out", "reads_lost", "template_removed",
                 "template_lost", "primer_kept", "tail_kept",
                 "terminus_kept", "flank_kept", "internal_kept", "pieces",
                 "split_wrongly", "template_out", "misplaced"]
CONSENSUS_MEASURES = ["segments", "missing", "beyond", "differences",
                      "errors", "ambiguous", "n_bases"]
MISPLACED = ("template_removed", "template_lost", "primer_kept",
             "flank_kept", "internal_kept")


def spread(values):
  """median, lowest, highest (the median of an even count rounded)."""
  m = statistics.median(values)
  if all(isinstance(v, int) for v in values):
    m = int(m) if m == int(m) else round(m, 1)
  else:
    m = round(m, 4)
  return [m, min(values), max(values)]


def header(keys, measures):
  cols = list(keys) + ["seeds"]
  for m in measures:
    cols += [m, m + "_min", m + "_max"]
  return "\t".join(cols)


def write_spread(path, keys, groups, measures, extra=None):
  """groups: {key tuple: [ {measure: value} per seed ]}"""
  with open(path, "w") as out:
    out.write(header(keys, measures) +
              ("\t" + "\t".join(extra) if extra else "") + "\n")
    for key in sorted(groups):
      rows = groups[key]
      fields = list(key) + [len(rows)]
      for m in measures:
        fields += spread([r[m] for r in rows])
      if extra:
        fields += [summary(rows, e) for e in extra]
      out.write("\t".join(str(f) for f in fields) + "\n")


def summary(rows, name):
  """The values of a text measure over the seeds, as value×count."""
  counts = {}
  for r in rows:
    counts[r[name]] = counts.get(r[name], 0) + 1
  return ",".join("%s×%d" % (v, counts[v]) for v in sorted(counts))


COMPUTED = ("misplaced", "template_out")


def read_values(r):
  values = {m: int(r[m]) for m in READ_MEASURES if m not in COMPUTED}
  values["misplaced"] = sum(values[m] for m in MISPLACED)
  values["template_out"] = values["template_removed"] + \
      values["template_lost"]
  return values


def reads(results):
  if not os.path.exists(os.path.join(results, "reads.tsv")):
    return
  groups = {}
  for r in configs.read_tsv(os.path.join(results, "reads.tsv")):
    values = read_values(r)
    groups.setdefault((r["condition"], r["config"]), []).append(values)
  write_spread(os.path.join(results, "reads_summary.tsv"),
               ("condition", "config"), groups, READ_MEASURES)


def consensus(results):
  if not os.path.exists(os.path.join(results, "consensus.tsv")):
    return
  runs = {}
  for r in configs.read_tsv(os.path.join(results, "consensus.tsv")):
    key = (r["condition"], r["config"], r["consensus"], r["seed"])
    run = runs.setdefault(key, dict.fromkeys(CONSENSUS_MEASURES, 0))
    run.setdefault("codon", "none")
    if r["cons_len"] == "NA":
      continue
    run["segments"] += 1
    run["missing"] += int(r["missing_5"]) + int(r["missing_3"])
    run["beyond"] += int(r["extra_5"]) + int(r["extra_3"])
    run["differences"] += int(r["subst"]) + int(r["ins"]) + int(r["del"])
    run["errors"] = run["beyond"] + run["differences"]
    run["ambiguous"] += int(r["ambiguous"])
    run["n_bases"] += int(r["n_bases"])
    if r["site_codon"] != "NA":
      run["codon"] = r["site_codon"]
  groups = {}
  for (cond, config, cons, _), run in runs.items():
    groups.setdefault((cond, config, cons), []).append(run)
  write_spread(os.path.join(results, "consensus_summary.tsv"),
               ("condition", "config", "consensus"), groups,
               CONSENSUS_MEASURES, extra=["codon"])


def errors(results):
  path = os.path.join(results, "error_rates.tsv")
  if not os.path.exists(path):
    return
  groups = {}
  for r in configs.read_tsv(path):
    values = read_values(r)
    values["max_errors"] = r["max_errors"]
    values["measured_error_rate"] = float(r["measured_error_rate"]) \
        if r["measured_error_rate"] != "NA" else 0.0
    groups.setdefault((r["error_rate"], r["config"]), []).append(values)
  write_spread(os.path.join(results, "error_summary.tsv"),
               ("error_rate", "config"), groups,
               READ_MEASURES + ["measured_error_rate"],
               extra=["max_errors"])


def timings(results):
  path = os.path.join(results, "timings", "measurements.tsv")
  if not os.path.exists(path):
    return
  groups, disturbed = {}, {}
  for r in configs.read_tsv(path):
    key = (r["set"], r["config"])
    if r["disturbed"] == "yes":
      disturbed[key] = disturbed.get(key, 0) + 1
      continue
    groups.setdefault(key, []).append(
        {"wall_s": float(r["wall_s"]), "cpu_s": float(r["cpu_s"]),
         "peak_mb": float(r["peak_mb"]), "load1": float(r["load1"]),
         "other_cpu_s": float(r["other_cpu_s"])})
  with open(os.path.join(results, "timings_summary.tsv"), "w") as out:
    measures = ["wall_s", "cpu_s", "peak_mb", "load1", "other_cpu_s"]
    out.write("set\tconfig\trounds\tdisturbed")
    for m in measures:
      out.write("\t%s\t%s_min\t%s_max" % (m, m, m))
    out.write("\n")
    for key in sorted(set(groups) | set(disturbed)):
      rows = groups.get(key, [])
      fields = list(key) + [len(rows), disturbed.get(key, 0)]
      for m in measures:
        values = [r[m] for r in rows]
        fields += ["%.2f" % v for v in
                   (statistics.median(values), min(values), max(values))] \
            if values else ["NA"] * 3
      out.write("\t".join(str(f) for f in fields) + "\n")


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  results = sys.argv[1]
  reads(results)
  consensus(results)
  errors(results)
  timings(results)


if __name__ == "__main__":
  main()
