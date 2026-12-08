#!/usr/bin/env python3
"""The output of the three classifiers as one call per sample and arm.

Reads <work dir>/nextclade/<pair>.<arm>/nextclade.tsv,
<work dir>/vadr/<pair>.<arm>/<pair>.<arm>.vadr.{sqa,alt} and
<work dir>/flumut/<pair>.<arm>.markers.tsv.

Usage: parse_calls.py <work dir> <arms.tsv> <out dir> [--polybasic N]

Writes into <out dir>:

  calls_sample.tsv   one row per pair, sample and arm: the clade, the HA
                     cleavage site and the pathotype it implies,
                     Nextclade's QC status, how many segments VADR passes
                     and which alerts it raises, the FluMut markers found
  calls_segment.tsv  one row per pair, sample, arm and segment: VADR's
                     model, group, verdict and alerts
  calls_markers.tsv  one row per pair, sample, arm and FluMut marker

--polybasic N: a cleavage site is polybasic when at least N of its
residues are R or K (default 4).
"""

import os
import sys

from call_tables import read_tsv, write_tsv

SAMPLE_FIELDS = ["pair", "sample_key", "sample_id", "run", "barcode", "role",
                 "arm", "clade", "cleavage_site", "pathotype",
                 "nextclade_qc", "nextclade_coverage",
                 "nextclade_substitutions", "vadr_segments", "vadr_pass",
                 "vadr_fail", "vadr_alerts", "vadr_ha_group",
                 "flumut_markers", "flumut_marker_list"]
SEGMENT_FIELDS = ["pair", "sample_key", "sample_id", "arm", "segment",
                  "length", "vadr", "model", "group", "subgroup", "alerts",
                  "fatal_alerts"]
MARKER_FIELDS = ["pair", "sample_key", "sample_id", "arm", "marker",
                 "mutations", "effect"]


def pathotype(motif, polybasic=4):
  """the pathotype the cleavage site implies: polybasic with at least
  <polybasic> R or K among its residues, else monobasic. Nextclade
  writes the motif as HA:341:RRR-KR; a residue it could not read is X
  (then 'unreadable'), a gap -."""
  if not motif:
    return "no site"
  site = motif.split(":")[-1]
  if "X" in site:
    return "unreadable"
  basic = sum(1 for residue in site if residue in "RK")
  return "polybasic" if basic >= polybasic else "monobasic"


def arm_dirs(folder):
  """[(pair, arm, name)] of the <pair>.<arm> entries of <folder>"""
  if not os.path.isdir(folder):
    return []
  return [tuple(name.split(".", 1)) + (name,)
          for name in sorted(os.listdir(folder))]


def nextclade_calls(work, polybasic=4):
  """{(pair, arm, sample key): calls} of Nextclade"""
  out = {}
  folder = os.path.join(work, "nextclade")
  for pair, arm, name in arm_dirs(folder):
    path = os.path.join(folder, name, "nextclade.tsv")
    if not os.path.exists(path):
      continue
    for row in read_tsv(path):
      key = row["seqName"].rsplit("_", 1)[0]
      site = row["cleavage_site"]
      out[(pair, arm, key)] = dict(
          clade=row["clade"] or "none",
          cleavage_site=site.split(":")[-1] if site else "",
          pathotype=pathotype(row["polybasic_cleavage_site"] or site,
                              polybasic),
          nextclade_qc=row["qc.overallStatus"] or "none",
          nextclade_coverage=row["coverage"],
          nextclade_substitutions=row["totalSubstitutions"])
  return out


def vadr_alerts(path):
  """{sequence: {alert: fails the sequence}} of VADR's .alt table, which
  holds the alerts of the features (a frameshift, a stop codon in a CDS)
  as well as those of the sequence"""
  out = {}
  if not os.path.exists(path):
    return out
  with open(path) as handle:
    for line in handle:
      field = line.split()
      if line.startswith("#") or len(field) < 9:
        continue
      sequence, fails, name = field[1], field[7], field[8]
      entry = out.setdefault(sequence, {})
      entry[name] = entry.get(name, False) or fails == "yes"
  return out


def vadr_calls(work):
  """[segment rows]: verdict and model of the .sqa table, with the
  alerts of the .alt table"""
  rows = []
  folder = os.path.join(work, "vadr")
  for pair, arm, name in arm_dirs(folder):
    path = os.path.join(folder, name, f"{name}.vadr.sqa")
    if not os.path.exists(path):
      continue
    alerts = vadr_alerts(os.path.join(folder, name, f"{name}.vadr.alt"))
    with open(path) as handle:
      for line in handle:
        field = line.split()
        if line.startswith("#") or len(field) < 13:
          continue
        seq, length, verdict = field[1], field[2], field[3]
        model, group, subgroup = field[5], field[6], field[7]
        key, segment = seq.rsplit("_", 1)
        raised = alerts.get(seq, {})
        rows.append(dict(
            pair=pair, arm=arm, sample_key=key, segment=segment,
            length=length, vadr=verdict, model=model, group=group,
            subgroup=subgroup if subgroup != "-" else "",
            alerts=",".join(sorted(raised)),
            fatal_alerts=",".join(sorted(a for a, bad in raised.items()
                                         if bad))))
  return rows


def flumut_calls(work):
  """[marker rows] of the markers table of each arm"""
  rows = []
  folder = os.path.join(work, "flumut")
  suffix = ".markers.tsv"
  if not os.path.isdir(folder):
    return rows
  for name in sorted(os.listdir(folder)):
    if not name.endswith(suffix):
      continue
    pair, arm = name[:-len(suffix)].split(".", 1)
    for row in read_tsv(os.path.join(folder, name)):
      rows.append(dict(pair=pair, arm=arm, sample_key=row["Sample"],
                       marker=row["Marker"],
                       mutations=row["Mutations in your sample"],
                       effect=row["Effect"]))
  return rows


def fasta_keys(work, pair, arm, kind):
  """the sample keys of <work>/fasta/<pair>.<arm>.<kind>.fasta: the
  samples the classifier was given (kind: ha for Nextclade, flumut for
  FluMut)"""
  path = os.path.join(work, "fasta", f"{pair}.{arm}.{kind}.fasta")
  with open(path) as handle:
    return {line[1:].strip().rsplit("_", 1)[0]
            for line in handle if line.startswith(">")}


def sample_calls(arms, clades, segments, markers, given=None):
  """[sample rows]: one per arm of <arms>. <given> is {(pair, arm):
  (keys given to Nextclade, keys given to FluMut)}: a sample not given
  to a classifier has the call "n/a" (the classifier does not apply: its
  HA is not H5, or it is not influenza A)"""
  by_sample = {}
  for row in segments:
    key = (row["pair"], row["arm"], row["sample_key"])
    entry = by_sample.setdefault(key, dict(segments=0, passed=0,
                                           alerts=set(), ha_group=""))
    entry["segments"] += 1
    entry["passed"] += row["vadr"] == "PASS"
    entry["alerts"].update(a for a in row["alerts"].split(",") if a)
    if row["segment"] == "HA":
      entry["ha_group"] = row["group"] + (
          f"/{row['subgroup']}" if row["subgroup"] else "")
  found = {}
  for row in markers:
    found.setdefault((row["pair"], row["arm"], row["sample_key"]),
                     set()).add(row["marker"])
  rows = []
  for arm in arms:
    key = (arm["pair"], arm["arm"], arm["sample_key"])
    clade = clades.get(key, {})
    entry = by_sample.get(key, dict(segments=0, passed=0, alerts=set(),
                                    ha_group=""))
    names = found.get(key, set())
    row = {f: arm[f] for f in ("pair", "sample_key", "sample_id", "run",
                               "barcode", "role", "arm")}
    nextclade_keys, flumut_keys = (given or {}).get(
        (arm["pair"], arm["arm"]), (None, None))
    skip_nextclade = (nextclade_keys is not None and
                      arm["sample_key"] not in nextclade_keys)
    row.update({f: "n/a" if skip_nextclade else clade.get(f, "")
                for f in ("clade", "cleavage_site", "pathotype",
                          "nextclade_qc", "nextclade_coverage",
                          "nextclade_substitutions")})
    row.update(
        vadr_segments=entry["segments"], vadr_pass=entry["passed"],
        vadr_fail=entry["segments"] - entry["passed"],
        vadr_alerts=",".join(sorted(entry["alerts"])),
        vadr_ha_group=entry["ha_group"], flumut_markers=len(names),
        # a FluMut marker can be a combination of mutations, whose name
        # holds "; ": the list is joined with | instead
        flumut_marker_list="|".join(sorted(names)))
    if flumut_keys is not None and arm["sample_key"] not in flumut_keys:
      row.update(flumut_markers=0, flumut_marker_list="n/a")
    rows.append(row)
  return rows


def main(work, arms_path, out_dir, *options):
  polybasic = 4
  if "--polybasic" in options:
    polybasic = int(options[options.index("--polybasic") + 1])
  arms = read_tsv(arms_path)
  sample_of = {(a["pair"], a["sample_key"]): a["sample_id"] for a in arms}
  clades = nextclade_calls(work, polybasic)
  segments = vadr_calls(work)
  markers = flumut_calls(work)
  for row in segments + markers:
    row["sample_id"] = sample_of[(row["pair"], row["sample_key"])]
  os.makedirs(out_dir, exist_ok=True)
  order = ("pair", "sample_key", "arm")
  write_tsv(os.path.join(out_dir, "calls_segment.tsv"), SEGMENT_FIELDS,
            sorted(segments, key=lambda r: tuple(r[f] for f in order)
                   + (r["segment"],)))
  write_tsv(os.path.join(out_dir, "calls_markers.tsv"), MARKER_FIELDS,
            sorted(markers, key=lambda r: tuple(r[f] for f in order)
                   + (r["marker"],)))
  given = {}
  if os.path.isdir(os.path.join(work, "fasta")):
    given = {(a["pair"], a["arm"]): (fasta_keys(work, a["pair"], a["arm"],
                                                "ha"),
                                     fasta_keys(work, a["pair"], a["arm"],
                                                "flumut"))
             for a in arms if a["irma"]}
  samples = sample_calls(arms, clades, segments, markers, given)
  write_tsv(os.path.join(out_dir, "calls_sample.tsv"), SAMPLE_FIELDS,
            sorted(samples, key=lambda r: tuple(r[f] for f in order)))
  print(f"{out_dir}: {len(samples)} sample calls, {len(segments)} segment "
        f"calls, {len(markers)} marker calls", file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:])
