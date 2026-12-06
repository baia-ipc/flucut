"""Coordinates of IRMA's untrimmed consensus against a reference: the
files of a segment in an IRMA run and the map from the reference's
positions to the consensus's."""

import glob
import os

from Bio import SeqIO
from Bio.Align import PairwiseAligner

# the IRMA file prefix of each gene (the matrix protein is MP)
IRMA_PREFIX = {
  "PB2": "A_PB2", "PB1": "A_PB1", "PA": "A_PA", "HA": "A_HA",
  "NP": "A_NP", "NA": "A_NA", "M": "A_MP", "NS": "A_NS",
}


def classifier_references(classifier_dir: str) -> dict:
  """The records the classifier mapped the sample's reads to, by id."""
  path = os.path.join(classifier_dir, "references.fasta")
  return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}


def make_aligner() -> PairwiseAligner:
  aligner = PairwiseAligner()
  aligner.mode = "global"
  aligner.match_score = 2
  aligner.mismatch_score = -1
  aligner.open_gap_score = -5
  aligner.extend_gap_score = -1
  aligner.end_gap_score = 0   # the ends of either sequence are free
  return aligner


ALIGNER = make_aligner()


def ref_to_irma_map(ref_seq: str, irma_seq: str) -> dict[int, int]:
  """1-based position of the reference -> 1-based position of the
  consensus, over the aligned blocks."""
  aln = ALIGNER.align(ref_seq, irma_seq)[0]
  ref_blocks, irma_blocks = aln.aligned
  mapping = {}
  for (rs, re_), (is_, ie_) in zip(ref_blocks, irma_blocks):
    for r_idx, i_idx in zip(range(rs, re_), range(is_, ie_)):
      mapping[r_idx + 1] = i_idx + 1
  return mapping


def find_irma_file(irma_dir: str, gene: str, ext: str) -> str | None:
  """The first <prefix>*.<ext> of the gene in an IRMA run's folder."""
  matches = sorted(glob.glob(os.path.join(irma_dir,
                                          f"{IRMA_PREFIX[gene]}*.{ext}")))
  return matches[0] if matches else None
