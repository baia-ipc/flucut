"""Pairwise alignment of consensus sequences, as columns.

Global alignment with affine gap costs (Biopython PairwiseAligner), so
that an internal deletion is placed as one gap and not scattered, and
free end gaps, so that a shorter consensus is not forced to the ends of
the longer one. N matches any base and an IUPAC code matches each of
its bases, so that the called bases guide the alignment.
"""

from Bio.Align import PairwiseAligner, substitution_matrices

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T",
         "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def _aligner():
    letters = "".join(IUPAC)
    m = substitution_matrices.Array(alphabet=letters, dims=2)
    for x in letters:
        for y in letters:
            m[x, y] = 2.0 if set(IUPAC[x]) & set(IUPAC[y]) else -3.0
    a = PairwiseAligner()
    a.mode = "global"
    a.substitution_matrix = m
    a.open_gap_score = -8.0
    a.extend_gap_score = -0.5
    a.end_gap_score = 0.0
    return a


ALIGNER = _aligner()


def columns(a, b):
    """The columns of a global alignment of a and b: (i, j, x, y), with
    i and j the 1-based positions in a and b (None at a gap) and x, y the
    characters ("-" at a gap)."""
    aln = ALIGNER.align(a, b)[0]
    sa, sb = ([int(v) for v in row] for row in aln.coordinates)
    out = [(p, None, a[p - 1], "-") for p in range(1, sa[0] + 1)]
    out += [(None, q, "-", b[q - 1]) for q in range(1, sb[0] + 1)]
    for k in range(len(sa) - 1):
        a0, a1, b0, b1 = sa[k], sa[k + 1], sb[k], sb[k + 1]
        if a1 > a0 and b1 > b0:
            out += [(a0 + t + 1, b0 + t + 1, a[a0 + t], b[b0 + t])
                    for t in range(a1 - a0)]
        elif a1 > a0:
            out += [(p + 1, None, a[p], "-") for p in range(a0, a1)]
        else:
            out += [(None, q + 1, "-", b[q]) for q in range(b0, b1)]
    out += [(p, None, a[p - 1], "-") for p in range(sa[-1] + 1, len(a) + 1)]
    out += [(None, q, "-", b[q - 1]) for q in range(sb[-1] + 1, len(b) + 1)]
    return out


def position_map(a, b):
    """Position in a -> position in b (None where a base of a faces a
    gap)."""
    return {i: j for i, j, _, _ in columns(a, b) if i is not None}
