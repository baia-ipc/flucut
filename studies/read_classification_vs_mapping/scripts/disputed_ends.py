#!/usr/bin/env python3
"""
Where flucut and the mapping disagree about a read end, ask the read.

Both methods say where a read end lies by a position on a reference, and
they need not choose the same reference record, so a disagreement can be
a difference of coordinates instead of a difference of judgement. This
script leaves the coordinates aside. For each end the two call
differently, it takes the bases the read itself carries there and
locates them with edlib on both references: an end whose bases reach the
terminus of the segment is terminal, one whose bases stop inside the
segment is internal, whatever either method said.

The reads are those flucut wrote, in their original orientation, so the
primer is already gone: the first and the last bases of a part are the
template the amplicon reached at its two ends. The ends of the two
methods are paired by their place in the read (as end_calls.py pairs
them), the probe of each taken from that end of the part, and named by
the side the mapping gives it. A part shorter than the probe cannot be
judged: its ends are counted as not placed. An end is terminal when the
probe stops at most the terminal window of the mapping (counted from the
conserved terminus, flucut's rule) from the end of a reference record,
the bases of the terminus the record carries left aside.

Nothing is mapped again and flucut is not run again.

Usage:
    disputed_ends.py [-j <n>] [-s <n>] <flucut_references.tsv>
                     <samples.tsv> <out_dir>

Options:
    -j <n>    samples analysed at a time [default: 8]
    -s <n>    samples to take (0: all of them) [default: 0]

Writes <out_dir>/disputed.tsv.gz, a row for each disputed end, and
<out_dir>/verdicts.tsv, the counts of what the reads said.
"""

import gzip
import json
import os
import sys
from collections import Counter
from multiprocessing import Pool

import edlib

from amplicon_classifier.flucut_classes import place_of_distance
from amplicon_classifier.table import read_table
from end_calls import (SIDE_NAMES, flucut_distance, load_flucut_refs,
                       mapping_call)
from predictions_eval.end_pairs import paired_ends
from predictions_eval.flucut_tags import parse_part
from summaries import CALL_WORDS

PROBE = 45          # bases of the read taken from the end
MAX_ERRORS = 0.35   # of the probe, for a place to count (nanopore)

FIELDS = ["sample_id", "read", "end", "segment", "flucut",
          "flucut_distance", "flucut_reference", "flucut_position",
          "mapping", "mapping_distance", "mapping_reference",
          "mapping_position", "on_mapping_reference", "mapping_beyond",
          "on_flucut_reference", "flucut_beyond", "probe"]

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def other_strand(seq: str) -> str:
  return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path: str) -> dict[str, str]:
  """The sequences of a FASTA file, by record name."""
  out: dict[str, str] = {}
  name, parts = None, []
  opener = gzip.open if path.endswith(".gz") else open
  with opener(path, "rt") as handle:
    for line in handle:
      if line.startswith(">"):
        if name:
          out[name] = "".join(parts)
        name, parts = line[1:].split()[0], []
      else:
        parts.append(line.strip())
  if name:
    out[name] = "".join(parts)
  return out


def parts_with_sequence(path: str) -> dict[str, list]:
  """The parts flucut wrote for each read, in order, with their tags and
  their sequence (the same grouping as end_calls.load_flucut)."""
  reads: dict[str, list] = {}
  name, tags, order = None, {}, 1
  with gzip.open(path, "rt") as handle:
    for i, line in enumerate(handle):
      if i % 4 == 0:
        head, _, tagtext = line.rstrip("\n").partition("\t")
        name = head[1:].split(" ", 1)[0]
        tags = dict(f.split(":Z:", 1) for f in tagtext.split("\t")
                    if ":Z:" in f)
        order = 1
        if "jf" in tags:
          name = name.rpartition("_")[0]
        if "sp" in tags:
          order = int(tags["sp"].partition("/")[0])
          name = name.rpartition("_")[0]
      elif i % 4 == 1:
        if "jf" in tags and any(o == order
                                for o, _, _ in reads.get(name, ())):
          continue
        reads.setdefault(name, []).append((order, tags,
                                           line.rstrip("\n")))
  return {n: [(t, s) for _, t, s in sorted(p, key=lambda x: x[0])]
          for n, p in reads.items()}


def where_it_reaches(probe: str, reference: str, t12: int, t13: int):
  """(template bases left beyond the probe, errors) at the best place of
  <probe> on either strand of <reference>, or None where it is not
  found. The probe is written so that its last base is the end of the
  read, so what is left beyond it, less the bases of the conserved
  terminus the record carries at that end (`t12` at its start, `t13` at
  its end), is the distance from the terminus."""
  best = None
  for text, terminus in ((reference, t13), (other_strand(reference), t12)):
    found = edlib.align(probe, text, mode="HW", task="locations")
    if found["editDistance"] < 0 or \
            found["editDistance"] > len(probe) * MAX_ERRORS:
      continue
    beyond = len(text) - 1 - found["locations"][0][1] - terminus
    if best is None or found["editDistance"] < best[1]:
      best = (beyond, found["editDistance"])
  return best


NOT_PLACED = "not placed"


def probe_of(sequence: str, at: int) -> str:
  """The bases of the part at its start (`at` 0, read towards the start)
  or at its end, so that the last base of the probe is the end of the
  part."""
  return other_strand(sequence[:PROBE]) if at == 0 else sequence[-PROBE:]


def place_on_references(out: dict, probe: str, mapping_ref: str,
                        flucut_ref: str, termini: dict, sequences: dict):
  """Locate <probe> on the record each method chose and say what its
  bases do there; an end without a probe (a part shorter than PROBE) is
  not placed. Adds on_mapping_reference and on_flucut_reference."""
  for which, ref in (("mapping", mapping_ref), ("flucut", flucut_ref)):
    text = sequences[which].get(ref)
    if not probe:
      out["on_" + which + "_reference"] = NOT_PLACED
    elif not text:
      out["on_" + which + "_reference"] = "no reference"
    else:
      found = where_it_reaches(probe, text, *termini[which])
      if found is None:
        out["on_" + which + "_reference"] = "not found"
      else:
        out["on_" + which + "_reference"] = place_of_distance(found[0])
        out[which + "_beyond"] = found[0]


def sample_job(job: tuple) -> tuple:
  sid, folder, reads_path, refs, window, flucut_fasta, mapping_fasta = job
  with open(os.path.join(folder, "classifier_summary.json")) as handle:
    summary = json.load(handle)
  mapping_refs = {r["name"]: (r["length"], r["terminus_12_bases"],
                              r["terminus_13_bases"], r["gene"])
                  for r in summary["references"]}
  flucut_seq = read_fasta(flucut_fasta)
  sequences = {"flucut": flucut_seq,
               "mapping": flucut_seq if mapping_fasta == flucut_fasta
               else read_fasta(mapping_fasta)}

  parts = parts_with_sequence(reads_path)
  bad: Counter = Counter()
  rows_out, counts = [], Counter()
  for read in read_table(os.path.join(folder, "reads.tsv.gz")):
    got = parts.get(read.name)
    # the same reads and parts as end_calls.py compares
    if got is None or read.unmapped or len(got) != len(read.layout):
      continue
    for (tags, sequence), unit in zip(got, read.layout):
      if unit is None:
        continue
      length, t12, t13, gene = mapping_refs[unit.reference]
      part = parse_part("0\t" + "\t".join(f"{k}:Z:{v}"
                                           for k, v in tags.items()))
      for at, pair in enumerate(paired_ends(part, unit)):
        f_call = CALL_WORDS[pair.flucut_call]
        f_d, f_ref, f_pos = flucut_distance(pair.flucut_position, refs,
                                            window, pair.flucut_call, bad)
        m_call, m_d, m_pos = mapping_call(pair.mapping, bad)
        if {f_call, m_call} != {"terminal", "internal"}:
          continue
        end = SIDE_NAMES[pair.side]
        probe = probe_of(sequence, at) if len(sequence) >= PROBE else ""
        out = {"sample_id": sid, "read": read.name, "end": end,
               "segment": gene, "flucut": f_call, "flucut_distance": f_d,
               "flucut_reference": f_ref, "flucut_position": f_pos,
               "mapping": m_call, "mapping_distance": m_d,
               "mapping_reference": unit.reference, "mapping_position": m_pos,
               "probe": probe}
        place_on_references(
            out, probe, unit.reference, f_ref,
            {"mapping": (t12, t13), "flucut": refs.get(f_ref, (0, 0, 0))[1:]},
            sequences)
        rows_out.append(out)
        counts[(end, f_call, m_call, out["on_mapping_reference"],
                out["on_flucut_reference"])] += 1
  return sid, rows_out, counts


def jobs(refs_path: str, samples_path: str, take: int):
  """The samples of the run, from the table the run recorded: it names
  the folders the stored outputs are in."""
  import csv
  flucut_refs = load_flucut_refs(refs_path)
  with open(samples_path) as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
  for n, row in enumerate(rows):
    if take and n >= take:
      return
    folder = row.get("classifier_dir") or os.path.join(
        row["processed_dir"], "classifier")
    flucut_dir = row["flucut_dir"]
    found = [f for f in sorted(os.listdir(flucut_dir))
             if f.endswith(".fastq.gz")] if os.path.isdir(flucut_dir) \
        else []
    if not found or not os.path.isdir(folder):
      print(f"no stored output: {row['sample']}", file=sys.stderr)
      continue
    with open(os.path.join(flucut_dir, "flucut_summary.json")) as handle:
      f = json.load(handle)
    with open(os.path.join(folder,
                           "classifier_summary.json")) as handle:
      mapping = json.load(handle)["inputs"]["references"]
    own = (f.get("references") or {}).get("file") or mapping
    if own not in flucut_refs:
      print(f"references not in the table: {own}", file=sys.stderr)
      continue
    yield (row["sample"], folder, os.path.join(flucut_dir, found[0]),
           flucut_refs[own], f["settings"]["terminal_window"], own,
           mapping)


def main(argv: list[str]) -> None:
  at_a_time, take, rest = 8, 0, []
  i = 0
  while i < len(argv):
    if argv[i] == "-j":
      at_a_time = int(argv[i + 1]); i += 2
    elif argv[i] == "-s":
      take = int(argv[i + 1]); i += 2
    else:
      rest.append(argv[i]); i += 1
  refs_path, samples_path, out = rest
  os.makedirs(out, exist_ok=True)

  counts: Counter = Counter()
  lines = []
  with Pool(at_a_time) as pool:
    for sid, rows, c in pool.imap_unordered(sample_job,
                                            jobs(refs_path, samples_path,
                                                 take)):
      counts.update(c)
      lines.extend(rows)
      print(f"{sid}: {len(rows):,} disputed ends", file=sys.stderr)

  with gzip.open(os.path.join(out, "disputed.tsv.gz"), "wt") as handle:
    handle.write("\t".join(FIELDS) + "\n")
    for row in lines:
      handle.write("\t".join(str(row.get(f, "")) for f in FIELDS) + "\n")
  with open(os.path.join(out, "verdicts.tsv"), "w") as handle:
    handle.write("end\tflucut\tmapping\ton_mapping_reference"
                 "\ton_flucut_reference\tends\n")
    for key, n in sorted(counts.items(), key=lambda x: -x[1]):
      handle.write("\t".join(map(str, key)) + f"\t{n}\n")
  print(f"{len(lines):,} disputed ends in all", file=sys.stderr)


if __name__ == "__main__":
  main(sys.argv[1:])
