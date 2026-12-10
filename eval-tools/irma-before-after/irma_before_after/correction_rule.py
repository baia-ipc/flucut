"""The rule of the consensus correction: an IRMA consensus corrected
column by column from the classes of the reads it was built from.

flucut writes a read with an internal deletion as its flanks, cut at the
junction (and at the short deletions next to it), named <read>_j1,
<read>_j2, ...; IRMA keeps the names in its alignment. Three classes of
reads are counted apart at each column of IRMA's plain consensus (A, C,
G, T, deletions, and the insertions after the column):

  di    the reads with an internal deletion (by the mapping: at least
        --min-deletion bases of the reference missing in the amplicon),
        whole or as flanks
  full  the 5' terminal reads (a primer at the 5' end, at the terminus;
        the 3' end may be missing)
  rest  the other reads (internal priming, fragments, ...)

The class of each read is given by the caller (correct.py takes it from
the classification of amplicon-classifier). A gap of LONG_GAP bases or
more in a read's alignment by IRMA is not counted as a deletion: the
read covers none of its columns, and keeps its class. Each class gets
IRMA's kind of call: a deletion where at least DEL_T of its reads have
one, an insertion where at least INS_T carry it (the thresholds of
IRMA's FLU-minion module: Nanopore reads often lack a base in a
homopolymer, and a simple majority of deletions there is not a
deletion), otherwise its majority base. The DI reads are judged against
the 5' terminal reads.

Only the DI region is decided, where a flank can be: from the segment
start to the last junction start, and from the first junction end to
the segment end. A junction is a place where at least MIN_CUTS flanks
end (or start) at a cut, within CUT_BIN columns.

  - the DI reads and the 5' terminal reads have the same majority: IRMA's
    call is kept (the DI reads only add depth);
  - they differ and at least `min_full` 5' terminal reads cover the column:
    the call of the 5' terminal reads, below IRMA's 50 reads if need be; a
    mixed-base code only from MIN_CODE 5' terminal reads (IRMA's own
    threshold), for the bases at MIN_AMBIG or more, and only where their
    majority is not IRMA's base (IRMA writes a code only for the
    variants it calls; none is added to its base);
  - they differ and fewer 5' terminal reads cover it: IRMA's call (that of
    the DI reads) is kept, and the column is flagged as resting on the
    DI reads: their base is still the most likely one, so it is not N (a
    column IRMA already masked with N is left as it is).

An insertion is decided the same way: one the 5' terminal reads call and
the DI reads do not is added; a column they call a deletion is removed.
"""

import re
from collections import Counter

import numpy as np

MIN_FULL = 30    # 5' terminal reads for a majority call (see docs)
# 5' terminal reads for a mixed-base code (IRMA's MIN_CONS_SUPPORT)
MIN_CODE = 50
MIN_AMBIG = 0.20
MIN_CUTS = 20    # flank ends at a junction
LONG_GAP = 20    # a gap this long in an alignment covers no column
CUT_BIN = 10
DEL_T = 0.75     # IRMA FLU-minion: a deletion in the consensus
INS_T = 0.75     # IRMA FLU-minion: an insertion in the consensus
ALLELES = "ACGT-"
CODE = {frozenset(v): k for k, v in {
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}.items()}
_PIECE = re.compile(r"^(.*)_j(\d+)$")
_LOOKUP = np.full(256, 5, dtype=np.int64)
for _i, _b in enumerate("ACGT"):
    _LOOKUP[ord(_b)] = _i
    _LOOKUP[ord(_b.lower())] = _i


class Counts:
    """Allele counts per column (A, C, G, T, deletion, other) and the
    insertions after each column, for one class of reads."""

    def __init__(self, length):
        self.alleles = np.zeros((length, 6), dtype=np.int64)
        self.insertions = [Counter() for _ in range(length)]

    def depth(self):
        return self.alleles[:, :5].sum(axis=1)

    def __add__(self, other):
        out = Counts(len(self.alleles))
        out.alleles = self.alleles + other.alleles
        out.insertions = [a + b for a, b in zip(self.insertions,
                                                other.insertions)]
        return out


def piece(name):
    """(read, k) for the k-th piece of a cut read; None for another read."""
    m = _PIECE.match(name)
    return (m.group(1), int(m.group(2))) if m else None


def count(bam, contig, length, class_of, gapped=None, gap_is_di=False):
    """The counts of each class (di, full, rest) over a segment, and the
    cuts: the columns (0-based) where a flank ends at a cut (left of a
    junction) and where one starts at a cut (right of it). class_of:
    read name as IRMA gives it -> class. `gapped`: a Counter, given the
    reads with a gap of LONG_GAP or more by name and class. `gap_is_di`: such a
    read is a DI read whatever its class (an alternative to the rule,
    for comparing the two)."""
    counts = {c: Counts(length) for c in ("di", "full", "rest")}
    pieces, last = {}, Counter()
    for read in bam.fetch(contig):
        if read.is_unmapped or read.is_secondary \
                or read.query_sequence is None:
            continue
        p = piece(read.query_name)
        cls = class_of(read.query_name)
        if any(op == 2 and n >= LONG_GAP for op, n in read.cigartuples):
            if gapped is not None:
                gapped[read.query_name, cls] += 1
            if gap_is_di:
                cls = "di"
        if p:
            pieces.setdefault(p[0], []).append(
                (p[1], read.reference_start, read.reference_end))
            last[p[0]] = max(last[p[0]], p[1])
        _add(counts[cls], read, length)
    left, right = Counter(), Counter()
    for name, ps in pieces.items():
        for k, start, end in ps:
            if k < last[name]:
                left[end - 1] += 1
            if k > 1:
                right[start] += 1
    return counts, left, right


def _add(cls, read, length):
    codes = _LOOKUP[np.frombuffer(read.query_sequence.encode(), np.uint8)]
    seq = read.query_sequence
    ref, q = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):  # aligned
            hi = min(ref + n, length)
            if hi > ref:
                np.add.at(cls.alleles, (np.arange(ref, hi),
                                        np.minimum(codes[q:q + hi - ref], 5)),
                          1)
            ref += n
            q += n
        elif op == 1:  # insertion after the column ref - 1
            if 0 < ref <= length:
                cls.insertions[ref - 1][seq[q:q + n].upper()] += 1
            q += n
        elif op == 2:  # deletion; a long gap is a junction: not covered
            if n < LONG_GAP:
                hi = min(ref + n, length)
                cls.alleles[ref:hi, 4] += 1
            ref += n
        elif op == 3:
            ref += n
        elif op == 4:
            q += n


def junction_region(left, right, length):
    """The columns (0-based) where a DI read can be: up to the last
    junction start and from the first junction end, a junction being a
    bin of CUT_BIN columns where at least MIN_CUTS flanks end (start) at
    a cut. None if the segment has no junction."""
    def places(cuts):
        bins = Counter()
        for c, n in cuts.items():
            bins[c // CUT_BIN] += n
        return [b for b, n in bins.items() if n >= MIN_CUTS]
    ends, starts = places(left), places(right)
    if not ends and not starts:
        return None
    last_start = (max(ends) + 1) * CUT_BIN - 1 if ends else -1
    first_end = min(starts) * CUT_BIN if starts else length
    return last_start, first_end


def majority(row):
    """The call of a row of counts as IRMA makes it: a deletion if at
    least DEL_T of the reads have one, otherwise the most frequent base
    (None without reads)."""
    total = row[:5].sum()
    if total == 0:
        return None
    if row[4] >= DEL_T * total or row[:4].sum() == 0:
        return "-"
    return ALLELES[int(np.argmax(row[:4]))]


def call_of_reference(row):
    """The call of the reference: its majority, or a mixed-base code
    of the bases at MIN_AMBIG or more when it has at least MIN_CODE reads."""
    total = row[:5].sum()
    best = majority(row)
    if total >= MIN_CODE and best != "-":
        mixed = frozenset(b for i, b in enumerate("ACGT")
                          if row[i] / total >= MIN_AMBIG)
        if len(mixed) > 1:
            return CODE[mixed]
    return best


def _inserted(counts, i, depth):
    """The insertion after column i carried by at least INS_T of the
    reads (its most frequent sequence), or ''."""
    c = counts.insertions[i]
    n = sum(c.values())
    if depth == 0 or n < INS_T * depth:
        return ""
    return c.most_common(1)[0][0]


def correct(plain, amended_at, di, reference, region, min_full=MIN_FULL):
    """The corrected consensus (characters per plain column, '-' for a
    removed column, plus insertions) and the decisions: one dict per
    column changed or flagged."""
    out, rows = [], []
    length = len(plain)
    d_di, d_ref = di.depth(), reference.depth()
    for i in range(length):
        own = amended_at.get(i + 1, "-")
        char, ins = own, ""
        inside = region is not None and (i <= region[0] or i >= region[1])
        if inside and d_di[i] > 0:
            m_di = majority(di.alleles[i])
            m_ref = majority(reference.alleles[i])
            if m_ref is None or m_di != m_ref:
                if d_ref[i] >= min_full:
                    # IRMA writes a code only for the variants it calls:
                    # where the reference has C's base as its majority,
                    # no code is added to it
                    char = (own if m_ref == own else
                            call_of_reference(reference.alleles[i]))
                    decision = "changed" if char != own else "kept"
                elif own != "N":
                    decision = "flagged: DI reads only"
                else:  # already N: nothing to flag
                    decision = "kept"
                if decision != "kept":
                    rows.append(_row(i, plain, own, char, m_di, m_ref,
                                     d_di[i], d_ref[i], di, reference,
                                     decision))
            ins_di = _inserted(di, i, d_di[i])
            ins_ref = _inserted(reference, i, d_ref[i])
            if ins_ref and ins_ref != ins_di and d_ref[i] >= min_full:
                ins = ins_ref
                rows.append(_row(i, plain, "+" + ins_di, "+" + ins_ref,
                                 ins_di, ins_ref, d_di[i], d_ref[i], di,
                                 reference, "insertion changed"))
        out.append(char + ins)
    return out, rows


def _row(i, plain, own, new, m_di, m_ref, n_di, n_ref, di, reference,
         decision):
    fmt = (lambda r: " ".join(f"{a}:{int(r[k])}" for k, a in
                              enumerate(ALLELES)))
    return {"column": i + 1, "plain": plain[i], "consensus": own,
            "corrected": new, "majority_di": m_di or "",
            "majority_full": m_ref or "", "di_depth": int(n_di),
            "full_depth": int(n_ref), "alleles_di": fmt(di.alleles[i]),
            "alleles_full": fmt(reference.alleles[i]),
            "decision": decision}
