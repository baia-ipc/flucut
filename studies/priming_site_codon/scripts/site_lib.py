"""The dataset, the settings and the priming site, shared by the scripts.

The dataset file is the one in the environment variable DATASET, the
settings file the one in SETTINGS (both set by run.sh). The dataset
gives the site with two resources:

  site_reference  FASTA of one reference sequence holding the site
  priming_site    YAML: codon_start and site_start (1-based on the
                  reference), site_length, primer_codon, template_codon,
                  segment (the IRMA gene of the reference, e.g. HA)

Positions are 0-based in the code.
"""

import functools
import os
import re

import yaml

from studylib import settings as study_settings
from studylib.dataset import Dataset
from Bio import SeqIO
from studylib.sequences import residue, translate_acgt as translate

# the reads mapped: as sequenced, and as written by flucut
READ_SETS = ("untrimmed", "trimmed")


def read_tsv(path):
  """the rows of a tab-separated table with a header, as dicts"""
  with open(path) as f:
    head = f.readline().rstrip("\n").split("\t")
    rows = []
    for line in f:
      parts = line.rstrip("\n").split("\t")
      if len(parts) == len(head):
        rows.append(dict(zip(head, parts)))
    return rows


def write_tsv(out, columns, rows):
  """a header and the rows (lists of values), sorted"""
  out.write("\t".join(columns) + "\n")
  for row in sorted(rows):
    out.write("\t".join(str(v) for v in row) + "\n")


@functools.cache
def dataset():
  return Dataset(os.environ["DATASET"])


@functools.cache
def settings():
  return study_settings.load(os.environ["SETTINGS"])


def setting(key):
  return settings()[key]


class PrimingSite:
  """the site on its reference, and how to find its codon in a
  consensus: by a protein motif around the residue or, where the
  primer's bases shift the frame there, by the template downstream"""

  def __init__(self, reference, definition, motif_before, motif_after,
               anchor_gap, anchor_length):
    self.name, self.reference = reference
    self.codon = int(definition["codon_start"]) - 1
    self.site = int(definition["site_start"]) - 1
    self.site_length = int(definition["site_length"])
    self.primer_codon = str(definition["primer_codon"]).upper()
    self.template_codon = str(definition["template_codon"]).upper()
    self.segment = str(definition["segment"])
    # the primer as it anneals at the site (IUPAC codes), if the dataset
    # gives it: site-codon then requires its bases in a primed read
    self.primer = str(definition.get("primer") or "").upper()
    if not 0 <= self.site <= self.codon < self.site + self.site_length:
      raise ValueError("the codon must lie in the site")
    if self.codon % 3:
      raise ValueError("the codon must be in the frame of the reference "
                       "(codon_start - 1 a multiple of 3)")
    ref = self.reference
    aa = self.codon // 3
    protein = translate(ref)
    self.motif_offset = motif_before
    self.motif = re.compile(
        re.escape(protein[aa - motif_before:aa]) + "(.)"
        + re.escape(protein[aa + 1:aa + 1 + motif_after]))
    end = self.codon + 3
    self.bridge = ref[end:end + anchor_gap]
    self.anchor = ref[end + anchor_gap:end + anchor_gap + anchor_length]
    # the codon's first base lies this far in front of the anchor
    self.anchor_offset = 3 + anchor_gap

  def masked(self):
    """the reference with the codon replaced by NNN"""
    ref = self.reference
    return ref[:self.codon] + "NNN" + ref[self.codon + 3:]

  def window(self, seq, codon):
    """the bases of <seq> over the site, given the codon's position"""
    start = codon - (self.codon - self.site)
    return seq[start:start + self.site_length]

  def by_motif(self, seq):
    """(residue, codon, window) found by the protein motif, or None"""
    for frame in range(3):
      m = self.motif.search(translate(seq[frame:]))
      if m:
        c = frame + (m.start() + self.motif_offset) * 3
        return m.group(1), seq[c:c + 3], self.window(seq, c)
    return None

  def by_anchor(self, seq):
    """(residue, codon, window) found by the template downstream of the
    codon, or None. The bases between the codon and the anchor must be
    those of the reference: where they are not, the consensus is wrong
    at the site and no codon is read."""
    i = seq.find(self.anchor)
    if i < self.anchor_offset + (self.codon - self.site):
      return None
    c = i - self.anchor_offset
    if seq[c + 3:i] != self.bridge:
      return None
    codon = seq[c:c + 3]
    return residue(codon), codon, self.window(seq, c)


def priming_site():
  """the PrimingSite of the dataset, with the settings"""
  ds = dataset()
  path = ds.get("resources.site_reference")
  records = [(r.id, str(r.seq).upper().replace("-", ""))
             for r in SeqIO.parse(path, "fasta")]
  if len(records) != 1:
    raise SystemExit(f"{path}: one record expected")
  with open(ds.get("resources.priming_site")) as f:
    definition = yaml.safe_load(f)
  return PrimingSite(records[0], definition, setting("motif_before"),
                     setting("motif_after"), setting("anchor_gap"),
                     setting("anchor_length"))
