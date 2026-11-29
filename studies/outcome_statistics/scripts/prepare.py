#!/usr/bin/env python3
"""The samples and rows each statistic is computed on, for the R scripts.

Usage:
  prepare.py proportions <out.tsv>
  prepare.py model <out.tsv> <labels.tsv>
  prepare.py tests <out.tsv> <settings.tsv>

Reads the definitions of the dataset (resource `reported_statistics`)
and the tables they name, and writes:

  proportions  one row per proportion and sample of its denominator:
               the texts of the proportion, the sample, its run, and
               whether it has the outcome (TRUE/FALSE)
  model        one row per sample, by sample: run, outcome, whether the
               sample is exposed and whether its property is recorded,
               depth, reads and the columns whose medians are reported;
               and the labels of the model, as name and value
  tests        one row per row of the table of tests, in its order: the
               family and subset each belongs to (TRUE/FALSE); and the
               table, the main family and the columns written, as name
               and value

The run of a sample is that of the dataset (column `run`).
"""

import csv
import os
import sys

import selection
import yaml
from studylib.dataset import Dataset

PROPORTION_COLUMNS = ["index", "proportion", "numerator_is",
                      "denominator_is", "source", "sample_id", "run",
                      "event"]


def read_tsv(path):
  """The rows of a tab-separated table as dicts, fields taken as they
  are (no quoting), as the R scripts read them."""
  with open(path, encoding="utf-8") as f:
    header = f.readline().rstrip("\n").split("\t")
    return [dict(zip(header, line.rstrip("\n").split("\t")))
            for line in f]


def write(path, rows, columns):
  with open(path, "w", newline="") as f:
    w = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


def definitions(ds):
  with open(ds.get("resources.reported_statistics")) as f:
    return yaml.safe_load(f)


def one_per_sample(ds, name):
  """The rows of a resource table by sample; every sample of the dataset
  must have exactly one."""
  rows = read_tsv(ds.get(f"resources.{name}"))
  by = {}
  for r in rows:
    if r["sample_id"] in by:
      raise SystemExit(f"{name}: sample {r['sample_id']} twice")
    by[r["sample_id"]] = r
  samples = {s["sample"] for s in ds.samples}
  if set(by) != samples:
    raise SystemExit(f"{name}: its samples are not those of the dataset")
  return by


def proportions(ds, conf, out):
  runs = {s["sample"]: s["run"] for s in ds.samples}
  rows = []
  for i, p in enumerate(conf["proportions"], start=1):
    if p.get("table"):
      table = one_per_sample(ds, p["table"])
    else:
      table = {s["sample"]: dict(s, sample_id=s["sample"])
               for s in ds.samples}
    among = selection.parse_filter(p.get("among", ""))
    event = selection.parse_filter(p.get("event", ""))
    if p.get("event_table"):
      having = {r["sample_id"]
                for r in read_tsv(ds.get(f"resources.{p['event_table']}"))
                if selection.passes(r, event)}
      has = lambda sid, r: sid in having  # noqa: E731
    else:
      has = lambda sid, r: selection.passes(r, event)  # noqa: E731
    for sid in sorted(table):
      r = table[sid]
      if not selection.passes(r, among):
        continue
      rows.append({"index": i, "proportion": p["name"],
                   "numerator_is": p["numerator_is"],
                   "denominator_is": p["denominator_is"],
                   "source": p["source"], "sample_id": sid,
                   "run": runs[sid],
                   "event": "TRUE" if has(sid, r) else "FALSE"})
  write(out, rows, PROPORTION_COLUMNS)


def model(ds, conf, out, labels_out):
  m = conf["chemistry_model"]
  table = one_per_sample(ds, m["table"])
  reads = one_per_sample(ds, m["reads_table"])
  outcome = selection.parse_filter(m["outcome"])
  rows = []
  for s in ds.samples:
    sid = s["sample"]
    r = table[sid]
    value = s[m["property"]]
    row = {"sample_id": sid, "run": s["run"],
           "outcome": "TRUE" if selection.passes(r, outcome) else "FALSE",
           "exposed": 0 if value == m["reference"] else 1,
           "recorded": "FALSE" if value == m["unrecorded"] else "TRUE",
           "depth": r[m["depth"]], "reads": reads[sid][m["reads"]]}
    for c in m["medians"]:
      row[c] = r[c]
    rows.append(row)
  rows.sort(key=lambda x: x["sample_id"])
  columns = ["sample_id", "run", "outcome", "exposed", "recorded", "depth",
             "reads"] + list(m["medians"])
  write(out, rows, columns)
  names = ["property", "outcome_name", "outcome_label", "outcome_noun",
           "term", "exposed_label", "reference", "group_label",
           "depth_name", "reads"]
  write(labels_out, [{"name": n, "value": m[n]} for n in names],
        ["name", "value"])


def tests(ds, conf, out, settings_out):
  t = conf["tests"]
  path = ds.get(f"resources.{t['table']}")
  groups = [(f"family_{f['name']}", selection.parse_terms(f["terms"]))
            for f in t["families"]]
  groups += [(f"subset_{f['name']}", selection.parse_terms(f["terms"]))
             for f in t["subsets"]]
  rows = []
  for r in read_tsv(path):
    rows.append({name: "TRUE" if selection.in_terms(r, terms) else "FALSE"
                 for name, terms in groups})
  write(out, rows, [g[0] for g in groups])
  write(settings_out,
        [{"name": "table", "value": path},
         {"name": "main_family", "value": t["main_family"]},
         {"name": "positions", "value": " ".join(t["positions"])}],
        ["name", "value"])


def main():
  ds = Dataset(os.environ["DATASET"])
  conf = definitions(ds)
  what, *paths = sys.argv[1:]
  {"proportions": proportions, "model": model, "tests": tests}[what](
      ds, conf, *paths)


if __name__ == "__main__":
  main()
