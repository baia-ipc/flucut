#!/usr/bin/env python3
"""The consensus sequences of each arm, as one FASTA per pair and arm.

IRMA writes two consensus sequences of each segment. The plain one
(<segment>.fasta, e.g. A_HA_H5.fasta) is the assembly as called; the
amended one (amended_consensus/<run>_<n>.fa) is the sequence a
laboratory deposits, with the positions below IRMA's depth threshold
masked. The amended files are numbered, not named, so the segment of
each is that of the plain consensus of the same length, and the one it
agrees with best over the called positions where several segments have
that length (each such naming is reported on stderr).

Headers are <sample key>_<segment>, the form FluMut reads.

Usage: consensus_fasta.py <arms.tsv> <fasta dir> <segments.tsv>
                          [--consensus amended|plain]

Writes <fasta dir>/<pair>.<arm>.fasta (every segment) and
<pair>.<arm>.ha.fasta (HA only, for Nextclade); <segments.tsv>: one row
per pair, sample, arm and segment, with the IRMA reference the segment
was assembled on, its length and its called bases.
"""

import os
import sys

from call_tables import read_tsv, write_tsv

AMBIGUOUS = set("NRYSWKMBDHVn")
SEGMENT_FIELDS = ["pair", "sample_key", "sample_id", "arm", "segment",
                  "reference", "length", "called", "called_fraction"]


def read_fasta(path):
  name, seq = None, []
  with open(path) as handle:
    for line in handle:
      line = line.strip()
      if line.startswith(">"):
        if name is not None:
          yield name, "".join(seq)
        name, seq = line[1:], []
      elif line:
        seq.append(line)
  if name is not None:
    yield name, "".join(seq)


def segment_of(reference):
  """HA from A_HA_H5, NA from A_NA_N1, MP from A_MP, HA from B_HA"""
  parts = reference.split("_")
  return parts[1] if len(parts) > 1 else reference


def is_called(base):
  return base not in AMBIGUOUS and base != "-"


def identity(a, b):
  """the fraction of agreeing bases over the positions called in both"""
  both = same = 0
  for x, y in zip(a, b):
    if not (is_called(x) and is_called(y)):
      continue
    both += 1
    same += x.upper() == y.upper()
  return same / both if both else 0.0


def plain_consensus(irma):
  """{IRMA reference: sequence} of the plain consensus files"""
  out = {}
  for entry in sorted(os.listdir(irma)):
    if entry.endswith(".fasta"):
      for name, seq in read_fasta(os.path.join(irma, entry)):
        out[name] = seq
  return out


def amended_consensus(irma):
  """[(file, sequence)] of the amended consensus, in file number order"""
  folder = os.path.join(irma, "amended_consensus")
  entries = sorted(os.listdir(folder),
                   key=lambda e: int(e.rsplit("_", 1)[1].split(".")[0]))
  return [(entry, seq) for entry in entries
          for _, seq in read_fasta(os.path.join(folder, entry))]


def name_segments(irma, notes, consensus="amended"):
  """[(reference, segment, sequence)] of the consensus asked for; the
  amended sequences named by identity are added to <notes>"""
  plain = plain_consensus(irma)
  if consensus == "plain":
    return [(ref, segment_of(ref), seq) for ref, seq in sorted(plain.items())]
  out, taken = [], set()
  for entry, seq in amended_consensus(irma):
    same_length = [r for r, s in plain.items()
                   if len(s) == len(seq) and r not in taken]
    if len(same_length) == 1:
      reference = same_length[0]
    else:
      free = [r for r in plain if r not in taken]
      score, reference = max((identity(seq, plain[r]), r)
                             for r in (same_length or free))
      notes.append(f"{irma}: {entry} named {reference} by identity "
                   f"{score:.3f}")
    taken.add(reference)
    out.append((reference, segment_of(reference), seq))
  return out


def main(arms_path, fasta_dir, segments_path, *options):
  consensus = "amended"
  if "--consensus" in options:
    consensus = options[options.index("--consensus") + 1]
  if consensus not in ("amended", "plain"):
    raise SystemExit(f"unknown consensus: {consensus}")
  os.makedirs(fasta_dir, exist_ok=True)
  notes, rows, handles = [], [], {}
  for arm in read_tsv(arms_path):
    if not arm["irma"]:
      continue
    name = f"{arm['pair']}.{arm['arm']}"
    if name not in handles:
      handles[name] = (open(os.path.join(fasta_dir, f"{name}.fasta"), "w"),
                       open(os.path.join(fasta_dir, f"{name}.ha.fasta"),
                            "w"))
    every, ha_only = handles[name]
    for reference, segment, seq in name_segments(arm["irma"], notes,
                                                 consensus):
      record = f">{arm['sample_key']}_{segment}\n{seq}\n"
      every.write(record)
      if segment == "HA":
        ha_only.write(record)
      called = sum(1 for c in seq if is_called(c))
      rows.append(dict(pair=arm["pair"], sample_key=arm["sample_key"],
                       sample_id=arm["sample_id"], arm=arm["arm"],
                       segment=segment, reference=reference,
                       length=len(seq), called=called,
                       called_fraction=round(called / len(seq), 4)
                       if seq else 0.0))
  for every, ha_only in handles.values():
    every.close()
    ha_only.close()
  write_tsv(segments_path, SEGMENT_FIELDS,
            sorted(rows, key=lambda r: (r["pair"], r["sample_key"],
                                        r["arm"], r["segment"])))
  for line in notes:
    print(line, file=sys.stderr)
  print(f"{fasta_dir}: {len(rows)} {consensus} sequences in "
        f"{len(handles)} arms; {len(notes)} named by identity",
        file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:])
