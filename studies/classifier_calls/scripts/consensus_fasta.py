#!/usr/bin/env python3
"""The consensus sequences of each arm, as one FASTA per pair and arm.

IRMA writes two consensus sequences of each segment. The plain one
(<segment>.fasta, e.g. A_HA_H5.fasta) is the assembly as called; the
amended one (amended_consensus/<run>_<n>.fa) is the sequence a
laboratory deposits, with the positions below IRMA's depth threshold
masked. The number of an amended file is its segment number
(irma_before_after.irma_output).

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
from irma_before_after.irma_output import GENES, IrmaRun
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

AMBIGUOUS = set("NRYSWKMBDHVn")
SEGMENT_FIELDS = ["pair", "sample_key", "sample_id", "arm", "segment",
                  "reference", "length", "called", "called_fraction"]


def segment_of(reference):
  """HA from A_HA_H5, NA from A_NA_N1, MP from A_MP, HA from B_HA"""
  parts = reference.split("_")
  return parts[1] if len(parts) > 1 else reference


def is_called(base):
  return base not in AMBIGUOUS and base != "-"


def plain_consensus(irma):
  """{IRMA reference: sequence} of the plain consensus files"""
  out = {}
  for entry in sorted(os.listdir(irma)):
    if entry.endswith(".fasta"):
      for record in SeqIO.parse(os.path.join(irma, entry), "fasta"):
        out[record.description] = str(record.seq)
  return out


def amended_consensus(irma):
  """[(file, sequence)] of the amended consensus, in file number order"""
  folder = os.path.join(irma, "amended_consensus")
  entries = sorted(os.listdir(folder),
                   key=lambda e: int(e.rsplit("_", 1)[1].split(".")[0]))
  return [(entry, str(record.seq)) for entry in entries
          for record in SeqIO.parse(os.path.join(folder, entry), "fasta")]


def name_segments(irma, consensus="amended"):
  """[(reference, segment, sequence)] of the consensus asked for"""
  run = IrmaRun(irma)
  if consensus == "plain":
    return [(ref, segment_of(ref), seq)
            for ref, seq in sorted(plain_consensus(irma).items())]
  return [(run.segment_name(n), GENES[n], seq)
          for n, seq in sorted(run.amended_segments().items())]


def main(arms_path, fasta_dir, segments_path, *options):
  consensus = "amended"
  if "--consensus" in options:
    consensus = options[options.index("--consensus") + 1]
  if consensus not in ("amended", "plain"):
    raise SystemExit(f"unknown consensus: {consensus}")
  os.makedirs(fasta_dir, exist_ok=True)
  rows, handles = [], {}
  for arm in read_tsv(arms_path):
    if not arm["irma"]:
      continue
    name = f"{arm['pair']}.{arm['arm']}"
    if name not in handles:
      handles[name] = (open(os.path.join(fasta_dir, f"{name}.fasta"), "w"),
                       open(os.path.join(fasta_dir, f"{name}.ha.fasta"),
                            "w"))
    every, ha_only = handles[name]
    for reference, segment, seq in name_segments(arm["irma"], consensus):
      record = SeqRecord(Seq(seq), id=f"{arm['sample_key']}_{segment}",
                         description="")
      SeqIO.write(record, every, "fasta-2line")
      if segment == "HA":
        SeqIO.write(record, ha_only, "fasta-2line")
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
  print(f"{fasta_dir}: {len(rows)} {consensus} sequences in "
        f"{len(handles)} arms",
        file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:])
