#!/usr/bin/env python3
"""
Every amplicon end of every sample, with the call of each method and
its distance from the segment terminus, from the stored per-read tables
(nothing is mapped and flucut is not run again).

For each sample this joins, read by read, the amplicons of the mapping
(`reads.tsv.gz` of amplicon-classifier) with the tags flucut wrote in
the titles of its reads: the parts of a read are compared with the
pieces of the read the mapping finds (its amplicons, and the amplicons
joined to them which do not map) when there are as many of each, as the
mapping check does, and the two ends of a part
are paired with those of its amplicon by their place in the read
(predictions_eval.end_pairs, as the mapping check does). Each end is
counted under the side the mapping gives it (5' or 3'), with

- the call of flucut (terminal, internal, not located, no primer) and
  the distance of its probe from the terminus, in template bases after
  the conserved terminus (flucut's positions are on its own reference
  records; the bases of the terminus a record carries are subtracted,
  see flucut_references.py);
- the call of the mapping, in the same words but for not located,
  which it has not (or undetermined, an end it cannot place), and the
  distance of its end from the terminus.
  The mapping's terminal window is flucut's default
  (amplicon_classifier.flucut_classes); flucut's calls are checked at the
  window of its run.

Distances are clipped to [-20, 61]; 61 stands for "more than 60".

An end not compared is counted under the side flucut takes it for, with
why: the read does not map (not influenza), or flucut writes another
number of parts than the mapping finds pieces, or the part faces an
amplicon which does not map (split otherwise). check_end_calls.py
checks that the compared ends are those of the summaries.

Usage:
    end_calls.py [-j <n>] [-t <samples.tsv>] <flucut_references.tsv> <out_dir>

Writes, for each sample, <out_dir>/<run>__<barcode>.ends.tsv.gz (counts
by end, segment, both calls, both distances and both primers, as
flucut's tags: fl, fr, ff) and .sites.tsv.gz (the ends either method
calls internal, by position on each method's reference, with both
primers), and <out_dir>/consistency.tsv (per sample: ends whose
stored call differs from the one recomputed from their distance).
"""

import csv
import gzip
import json
import os
import subprocess
import sys
from collections import Counter
from multiprocessing import Pool

from amplicon_classifier.flucut_classes import place_of_distance
from amplicon_classifier.table import read_table
from predictions_eval.end_pairs import flucut_ends, paired_ends
from predictions_eval.flucut_tags import parse_part
from summaries import CALL_WORDS, load_summaries, step_dir

DMIN, DMAX = -20, 61
NOT_COMPARED = "split otherwise"
NOT_INFLUENZA = "not influenza"
SIDE_NAMES = {"left": "5'", "right": "3'"}


def clip(d: int) -> int:
  return max(DMIN, min(DMAX, d))


def load_flucut_refs(path: str) -> dict[str, dict]:
  refs: dict[str, dict] = {}
  with open(path) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
      refs.setdefault(row["fasta"], {})[row["reference"]] = (
          int(row["length"]), int(row["terminus_12_bases"]),
          int(row["terminus_13_bases"]))
  return refs


def titles(path: str):
  """The titles of the records of a gzipped FASTQ file."""
  proc = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE,
                          text=True, bufsize=1 << 20)
  for i, line in enumerate(proc.stdout):
    if i % 4 == 0:
      yield line.rstrip("\n")
  if proc.wait() != 0:
    raise RuntimeError(f"cannot read {path}")


def flucut_distance(position: tuple | None, refs: dict, window: int,
                    call: str, bad: Counter) -> tuple:
  """(distance from the terminus, reference, 1-based position) of the
  probe of an end of flucut (`position` as parse_part() gives it)."""
  if position is None:
    return (None, ".", ".")
  ref, at, reverse = position
  length, t12, t13 = refs[ref]
  distance = (length - 1 - at if reverse else at) - (t13 if reverse else t12)
  bad["flucut ends located"] += 1
  if (call == "terminal") != (distance <= window):
    bad["flucut call not that of its distance"] += 1
  return (clip(distance), ref, at + 1)


def load_flucut(path: str) -> dict[str, list]:
  """The parts flucut wrote for each read, in order, each as
  parse_part() gives it."""
  parts: dict[str, list] = {}
  for title in titles(path):
    head, _, tagtext = title.partition("\t")
    name = head[1:].split(" ", 1)[0]
    tags = dict(f.split(":Z:", 1) for f in tagtext.split("\t")
                if ":Z:" in f)
    k = 1
    if "jf" in tags:
      # a flank of a read (or part) cut at a deletion junction,
      # <name>_j<n>: the flanks carry the ends of the whole read, which
      # is entered once
      name = name.rpartition("_")[0]
    if "sp" in tags:
      k = int(tags["sp"].partition("/")[0])
      name = name.rpartition("_")[0]
    if "jf" in tags and any(j == k for j, _ in parts.get(name, ())):
      continue
    parts.setdefault(name, []).append((k, parse_part("0\t" + tagtext)))
  return {n: [e for _, e in sorted(p)] for n, p in parts.items()}


def mapping_call(end, bad: Counter) -> tuple:
  """(call, distance, 1-based position) of an end of the mapping. Of
  the ends it places (terminal, internal), the call is checked against
  the distance."""
  if end.call == "no primer":
    return ("no primer", None, end.pos + 1)
  if end.call in ("terminal", "internal"):
    bad["mapping ends placed"] += 1
    if end.call != place_of_distance(end.distance):
      bad["mapping call not that of its distance"] += 1
  return (CALL_WORDS[end.call], clip(end.distance), end.pos + 1)


def sample_tables(job: tuple) -> tuple[str, Counter]:
  sid, classifier_dir, flucut_reads, flucut_refs, window, out = job
  with open(os.path.join(classifier_dir, "classifier_summary.json")) \
          as handle:
    summary = json.load(handle)
  genes = {r["name"]: r["gene"] for r in summary["references"]}
  bad: Counter = Counter()
  flucut = load_flucut(flucut_reads)
  ends: Counter = Counter()
  sites: Counter = Counter()
  for read in read_table(os.path.join(classifier_dir, "reads.tsv.gz")):
    parts = flucut.get(read.name)
    if parts is None:
      continue
    same = not read.unmapped and len(parts) == len(read.layout)
    for i, part in enumerate(parts):
      unit = read.layout[i] if same else None
      if unit is None:
        truth = NOT_INFLUENZA if read.unmapped else NOT_COMPARED
        for side, primer, call in flucut_ends(part):
          ends[SIDE_NAMES[side], ".", CALL_WORDS[call], None, primer,
               truth, None, None] += 1
        continue
      gene = genes[unit.reference]
      for pair in paired_ends(part, unit):
        f_call = CALL_WORDS[pair.flucut_call]
        f_d, f_ref, f_pos = flucut_distance(
            pair.flucut_position, flucut_refs, window, pair.flucut_call,
            bad)
        m_call, m_d, m_pos = mapping_call(pair.mapping, bad)
        end = SIDE_NAMES[pair.side]
        f_primer, m_primer = pair.flucut_primer, pair.mapping.flucut_primer
        ends[end, gene, f_call, f_d, f_primer, m_call, m_d, m_primer] += 1
        if "internal" in (m_call, f_call):
          sites[end, gene, unit.reference, m_pos, m_call, m_d, m_primer,
                unit.category, f_call, f_d, f_ref, f_pos, f_primer] += 1
  name = sid.replace("/", "__")
  write(os.path.join(out, name + ".ends.tsv.gz"),
        "end\tsegment\tflucut\tflucut_distance\tflucut_primer\tmapping"
        "\tmapping_distance\tmapping_primer\tends", ends)
  write(os.path.join(out, name + ".sites.tsv.gz"),
        "end\tsegment\tmapping_reference\tmapping_position\tmapping"
        "\tmapping_distance\tmapping_primer\tmapping_category\tflucut"
        "\tflucut_distance\tflucut_reference\tflucut_position"
        "\tflucut_primer\tends", sites)
  return sid, bad


def _text(v) -> str:
  return "." if v is None else str(v)


def write(path: str, header: str, counts: Counter) -> None:
  lines = sorted("\t".join(map(_text, k)) + f"\t{n}\n"
                 for k, n in counts.items())
  with open(path, "wb") as raw, \
          gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
    handle.write((header + "\n" + "".join(lines)).encode())


def jobs(refs_path: str, out: str, samples_path: str | None = None):
  """The samples to read. Without <samples_path> they come from the
  dataset; with it, from a table naming the folders of the stored
  outputs (sample, flucut_dir, classifier_dir), which is what a run
  whose dataset has since moved is read with."""
  flucut_refs = load_flucut_refs(refs_path)

  def one(sid, classifier_dir, flucut_dir, reads_name, mapping_refs):
    f_summary = os.path.join(flucut_dir, "flucut_summary.json")
    with open(f_summary) as handle:
      f = json.load(handle)
    window = f["settings"]["terminal_window"]
    # flucut's ends are placed on flucut's own reference set (its summary
    # names the file), which need not be the set the classifier maps to
    own = (f.get("references") or {}).get("file") or mapping_refs
    return (sid, classifier_dir, os.path.join(flucut_dir, reads_name),
            flucut_refs[own], window, out)

  if samples_path:
    with open(samples_path) as handle:
      rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
      folder = row.get("classifier_dir") or os.path.join(
          row["processed_dir"], "classifier")
      flucut_dir = row["flucut_dir"]
      found = [f for f in sorted(os.listdir(flucut_dir))
               if f.endswith(".fastq.gz")] \
          if os.path.isdir(flucut_dir) else []
      summary = os.path.join(folder, "classifier_summary.json")
      if not found or not os.path.exists(summary):
        print(f"no stored output: {row['sample']}", file=sys.stderr)
        continue
      with open(summary) as handle:
        mapping_refs = json.load(handle)["inputs"]["references"]
      yield one(row["sample"], folder, flucut_dir, found[0], mapping_refs)
    return

  for row, s in load_summaries():
    inputs = s["inputs"]
    yield one(row["sample_id"], step_dir(row, "classifier"),
              row["flucut_dir"],
              os.path.basename(inputs["flucut_reads"]),
              inputs["references"])


def main(args: list[str]) -> None:
  threads, samples_path = 1, None
  while args[:1] in (["-j"], ["-t"]):
    if args[0] == "-j":
      threads, args = int(args[1]), args[2:]
    else:
      samples_path, args = args[1], args[2:]
  if len(args) != 2:
    sys.exit(__doc__)
  refs_path, out = args
  os.makedirs(out, exist_ok=True)
  checks = []
  with Pool(threads) as pool:
    for sid, bad in pool.imap(sample_tables,
                              list(jobs(refs_path, out, samples_path))):
      checks.append((sid, bad))
      print(f"{sid}: done", flush=True)
  keys = ["flucut ends located", "flucut call not that of its distance",
          "mapping ends placed",
          "mapping call not that of its distance"]
  with open(os.path.join(out, "consistency.tsv"), "w") as handle:
    handle.write("sample_id\t" + "\t".join(k.replace(" ", "_")
                                           for k in keys) + "\n")
    for sid, bad in sorted(checks):
      handle.write(sid + "\t" + "\t".join(str(bad[k]) for k in keys)
                   + "\n")


if __name__ == "__main__":
  main(sys.argv[1:])
