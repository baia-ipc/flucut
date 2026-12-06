"""A coding sequence of a reference, and a consensus aligned to it.

The positions of a consensus are carried to the coding sequence of a
reference by a local alignment, so that insertions and deletions before
a position do not shift it. Codons with IUPAC codes are translated to
every amino acid they can stand for.
"""

import itertools
import re

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq


def reference_cds(fasta: str, name: str) -> str:
    """Longest open reading frame of a reference record."""
    record = next(r for r in SeqIO.parse(fasta, "fasta") if r.id == name)
    return longest_orf(str(record.seq).upper())


def longest_orf(seq: str) -> str:
    """Longest open reading frame of a sequence, from a Met to a stop."""
    best = ""
    for frame in range(3):
        sub = seq[frame:]
        protein = str(Seq(sub[:len(sub) // 3 * 3]).translate())
        for m in re.finditer(r"M[^*]*\*", protein):
            if 3 * (m.end() - m.start()) > len(best):
                best = sub[3 * m.start():3 * m.end()]
    return best


def _aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score, aligner.mismatch_score = 2, -3
    aligner.open_gap_score, aligner.extend_gap_score = -5, -2
    return aligner


def map_positions(consensus: str, cds: str) -> dict[int, int]:
    """Position of the consensus aligned to each position of the
    reference CDS (both 0-based); positions in a gap are missing."""
    clean = re.sub(r"[^ACGT]", "N", consensus.upper())
    alignment = _aligner().align(clean, cds)[0]
    out = {}
    for (t0, t1), (q0, q1) in zip(*alignment.aligned):
        for i in range(q1 - q0):
            out[q0 + i] = t0 + i
    return out


def call_amino_acid(codon: str) -> str:
    """Amino acid(s) of a codon with IUPAC codes: 'I', 'K', 'I/K', ..."""
    if len(codon) != 3 or "-" in codon:
        return ""
    options = [ambiguous_dna_values.get(b, "N") for b in codon.upper()]
    if any(o == "N" or len(o) == 4 for o in options):
        return "X"
    aas = sorted({str(Seq("".join(c)).translate())
                  for c in itertools.product(*options)})
    return "/".join(aas)
