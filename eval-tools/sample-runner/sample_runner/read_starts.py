"""Whether trimming corrected a consensus position or cost it: the reads
at the position grouped by where they end, and the primer the local
sequence resembles.

The reads are grouped by where they start, and the local sequence is
scored by its similarity to the primer. A read primed
inside a segment begins with the primer's bases, not the template's. In
the alignments of the untrimmed reads to the untrimmed consensus (IRMA's
BAM of the run without flucut), the reads at a position p (1-based) are
split by the ends of their primary alignment, L and R (1-based, first
and last aligned base):

  start    p - W <= L <= p    the Uni12 end of the amplicon lies within
                              W bases upstream of p, or at it
  end      p <= R <= p + W    the Uni13 end lies within W bases
                              downstream
  through  the others         the read runs through p from a primer
                              elsewhere: its base at p is template

Each group is counted by the base it carries at p (A, C, G, T, - for a
deletion), and called as IRMA calls a consensus: the most frequent base,
with an IUPAC code where another base reaches MIN_AMBIG of the bases.

  verdict  corrected  the through reads call what the trimmed consensus
                      calls, and not what the untrimmed one calls
           cost       the reverse: trimming removed genuine template
           unresolved the through reads call both, or neither
           too few reads  fewer than MIN_THROUGH through reads
"""

import collections

import pysam

W = 10              # bases: the primers are 12 and 13 bases long
MIN_THROUGH = 20
MIN_AMBIG = 0.20
CODE = {frozenset(v): k for k, v in {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
    "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
    "V": "ACG", "N": "ACGT"}.items()}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def group_counts(bam_path: str, contig: str, p: int) -> dict:
    """{group: Counter of bases} of the primary alignments over the
    1-based position p."""
    groups = {g: collections.Counter() for g in ("start", "end", "through")}
    with pysam.AlignmentFile(bam_path) as bam:
        for col in bam.pileup(contig, p - 1, p, truncate=True,
                              stepper="nofilter", max_depth=10 ** 8,
                              min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or pr.is_refskip:
                    continue
                base = "-" if pr.is_del else \
                    a.query_sequence[pr.query_position].upper()
                left, right = a.reference_start + 1, a.reference_end
                if p - W <= left <= p:
                    groups["start"][base] += 1
                elif p <= right <= p + W:
                    groups["end"][base] += 1
                else:
                    groups["through"][base] += 1
    return groups


def call(counts: collections.Counter) -> str:
    """The call of a group as IRMA would make it: '-' if a deletion is
    the most frequent, else the most frequent base with an IUPAC code for
    the bases at MIN_AMBIG or above."""
    if not sum(counts.values()):
        return ""
    top = counts.most_common(1)[0][0]
    if top == "-":
        return "-"
    bases = {b: n for b, n in counts.items() if b in "ACGT"}
    total = sum(bases.values())
    kept = frozenset(b for b, n in bases.items() if n / total >= MIN_AMBIG)
    return CODE.get(kept | {top}, "N")


def verdict(through: collections.Counter, before: str, after: str) -> str:
    if sum(through.values()) < MIN_THROUGH:
        return "too few reads"
    c = call(through)
    if c == after and c != before:
        return "corrected"
    if c == before and c != after:
        return "cost"
    return "unresolved"


IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
         "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def options(code: str) -> set:
    """The bases an IUPAC code stands for ('-' and '' give nothing)."""
    return set(IUPAC.get(code, ""))


def _revcomp(seq: str) -> str:
    pairs = {"R": "Y", "Y": "R", "K": "M", "M": "K", "B": "V", "V": "B",
             "D": "H", "H": "D", "S": "S", "W": "W", "N": "N"}
    return "".join(pairs.get(b, b.translate(COMPLEMENT))
                   for b in reversed(seq))


def primer_match(seq: str, p: int, primers: dict[str, tuple]) -> dict:
    """The best match of a primer over the bases around the 1-based
    position p of seq, without gaps: for each primer every placement
    covering p is tried. Returns the primer, its mismatches, the
    1-based index of p in it (from its 5' end, as primed on the plus
    strand for the left primer, on the minus strand for the right one)
    and the primer's base at p, as read on the plus strand (an IUPAC
    code where the primer is degenerate there)."""
    best = None
    for name, (side, primer) in primers.items():
        plus = primer if side == "left" else _revcomp(primer)
        n = len(plus)
        for s in range(p - n, p):          # 0-based start covering p - 1
            if s < 0 or s + n > len(seq):
                continue
            mism = sum(x not in IUPAC.get(y, y)
                       for x, y in zip(seq[s:s + n], plus))
            if best is None or mism < best["mismatches"]:
                k = p - 1 - s
                best = {"primer": name, "mismatches": mism,
                        "primer_index": k + 1 if side == "left" else n - k,
                        "primer_base": plus[k]}
    return best or {"primer": "", "mismatches": "", "primer_index": "",
                    "primer_base": ""}


def evidence(bam_path: str | None, contig: str, p: int | None,
             before: str, after: str) -> dict:
    """The columns of one changed position: counts and calls of each
    group, the share of reads that start or end there, and the
    verdict."""
    if bam_path is None or p is None:
        return {"verdict": "not assessed (gap in the untrimmed consensus)"
                if p is None else "not assessed (no BAM)"}
    g = group_counts(bam_path, contig, p)
    n = {k: sum(v.values()) for k, v in g.items()}
    total = sum(n.values())
    out = {"reads_start": n["start"], "reads_end": n["end"],
           "reads_through": n["through"],
           "share_primed_here": round((n["start"] + n["end"]) / total, 4)
           if total else "",
           "call_start": call(g["start"]), "call_end": call(g["end"]),
           "call_through": call(g["through"]),
           "bases_start": _text(g["start"]), "bases_end": _text(g["end"]),
           "bases_through": _text(g["through"])}
    out["verdict"] = verdict(g["through"], before, after)
    return out


def _text(c: collections.Counter) -> str:
    return " ".join(f"{b}:{c.get(b, 0)}" for b in "ACGT-")
