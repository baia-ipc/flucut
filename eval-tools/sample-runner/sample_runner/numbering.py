"""The residue numbers of the whole-genome comparison.

The codons of a consensus are read on the reference amplicon-classifier
chose for the sample (coding.py). That reference differs between
samples, and so would its residue numbers: an H5 HA of clade 2.3.4.4b
with the cleavage site RERRRRKR is one residue longer than one with
REKRRKR, and every residue after the site would move by one. The
residues are therefore numbered on a fixed set of records, the
numbering set (setting `residue_numbering`): the protein of the chosen
reference is aligned to the protein of each record of the set, and the
record with the best score numbers it. A residue of the chosen reference
that the numbering record lacks (an insertion) takes the number of the
residue before it with a letter: 345a, 345b. Residues are counted from
the initiator methionine (Met = 1), as in the site settings.
"""

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

from sample_runner.cds_alignment import longest_orf

LETTERS = "abcdefghijklmnopqrstuvwxyz"


def protein(cds: str) -> str:
    """The translation of a coding sequence, with X for any residue the
    substitution matrix does not know (ambiguous codons)."""
    aa = str(Seq(cds[:len(cds) // 3 * 3]).translate()).rstrip("*")
    return "".join(a if a in ALPHABET else "X" for a in aa)


def aligner() -> PairwiseAligner:
    a = PairwiseAligner()
    a.mode = "global"
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score = -10
    a.extend_gap_score = -0.5
    a.end_gap_score = 0
    return a


ALPHABET = set(substitution_matrices.load("BLOSUM62").alphabet) - {"*"}


class NumberingSet:
    """The records the residues are numbered on, with their proteins."""

    def __init__(self, fasta: str):
        self.proteins = {}
        for record in SeqIO.parse(fasta, "fasta"):
            cds = longest_orf(str(record.seq).upper())
            if cds:
                self.proteins[record.id] = protein(cds)
        self.aligner = aligner()

    def number(self, cds: str) -> tuple[str, dict[int, str]]:
        """(name of the numbering record, {residue of <cds>, 1-based:
        its number on that record}) for the coding sequence of a chosen
        reference; ("", {}) if the set is empty."""
        query = protein(cds)
        best = None
        for name, target in self.proteins.items():
            score = self.aligner.score(query, target)
            if best is None or score > best[0]:
                best = (score, name)
        if best is None or not query:
            return "", {}
        name = best[1]
        alignment = self.aligner.align(query, self.proteins[name])[0]
        return name, labels(alignment, len(query))


def labels(alignment, length: int) -> dict[int, str]:
    """Residue of the query (1-based) -> its number on the target, or the
    number before it with a letter where the target has a gap; residues
    before the first aligned one are left out."""
    on_target = {}
    for (q0, q1), (t0, _) in zip(*alignment.aligned):
        for i in range(q1 - q0):
            on_target[q0 + i] = t0 + i + 1
    out, last, extra = {}, None, 0
    for q in range(length):
        if q in on_target:
            last, extra = on_target[q], 0
            out[q + 1] = str(last)
        elif last is not None:
            out[q + 1] = f"{last}{LETTERS[min(extra, len(LETTERS) - 1)]}"
            extra += 1
    return out
