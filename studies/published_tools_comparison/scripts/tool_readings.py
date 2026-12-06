"""The readings of the tools, in one form: the residue a tool reads at a
position of a protein, and the frameshifts it warns of.

FluMut: work/flumut/positions.tsv and checks.tsv (flumut_positions.py).
Nextclade: its table of calls and its translation of the haemagglutinin.
Both name a sample by its key (common.sample_key); Nextclade adds the
segment, <key>_HA.
"""

import re

from study_common import read_rows
from studylib.sequences import fasta_by_name

FRAMESHIFT_START = re.compile(r"from position (\d+)")
MUTATION_POSITION = re.compile(r":(\d+)")
PROTEIN = re.compile(r'protein "([^"]+)"')
NEXTCLADE_SHIFT = re.compile(r"([A-Za-z0-9_-]+):(\d+)(?:-(\d+))?")


def flumut_residues(path):
  """{(sample key, protein, position): residue} of FluMut's positions"""
  out = {}
  for row in read_rows(path):
    position = int(MUTATION_POSITION.search(row["mutation"]).group(1))
    out.setdefault((row["sample"], row["protein"], position), row["residue"])
  return out


def flumut_checks(path, check):
  """{(sample key, protein): [start of each, or the position of a
  truncation]} of the checks of one kind (FrameshiftCheck,
  TruncationCheck)"""
  out = {}
  for row in read_rows(path):
    if row["check"] != check:
      continue
    protein = PROTEIN.search(row["message"]).group(1)
    where = FRAMESHIFT_START.search(row["message"]) \
        or re.search(r" at (\d+)$", row["message"])
    out.setdefault((row["sample"], protein), []).append(int(where.group(1)))
  return out


def nextclade_table(path):
  """{sample key: row} of Nextclade's table of calls"""
  return {row["seqName"].rsplit("_", 1)[0]: row for row in read_rows(path)}


def nextclade_translations(path, gene):
  """{sample key: residues} of the translation of <gene>"""
  suffix = "_" + gene
  return {name[:-len(suffix)] if name.endswith(suffix) else name: seq
          for name, seq in fasta_by_name(path, upper=False).items()}


def nextclade_frameshifts(row, gene):
  """the first nucleotides of the frameshifts of <gene> in a row of
  Nextclade's table (frameShifts: HA:346-569,...)"""
  return [int(m.group(2)) for m in
          NEXTCLADE_SHIFT.finditer(row.get("frameShifts", ""))
          if m.group(1) == gene]
