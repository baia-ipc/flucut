"""One segment of a pair of IRMA runs, and the row of a changed
position.

A Side is one segment of one run: its plain and amended consensus, the
allele counts of its tables, its alignment to the reference the
classifier chose for the sample, and the markers of that segment read on
it. A changed position becomes one row, with the depth and the alleles
of both runs, what the change does to the protein, the marker it falls
on and, for the trimming pair, the reads behind it (read_starts.py).
"""

from sample_runner import coding
from sample_runner import consensus_pairs as cp
from sample_runner import markers as mk
from sample_runner import read_starts as rs

NEAR_GAP = 20       # columns: a change this close to a long gap is near it


class Side:
    """One segment of one run: its sequences, tables, markers and the
    codons of the reference it is aligned to."""

    def __init__(self, run: cp.IrmaRun, n: int, table: list[dict],
                 reference=None):
        self.name = run.segment_name(n)
        self.gene = run.genes[n]
        self.plain = run.plain(n) or ""
        amended = run.amended(n)
        self.amended = cp.amended_at(self.plain, amended) \
            if self.plain and amended else {}
        self.alleles = run.alleles(n) if self.plain else {}
        self.bam = run.bam(n)
        self.reference = reference
        self.ref_positions = reference.positions(self.plain) \
            if reference is not None and self.plain else {}
        self.codons = reference.codons(self.ref_positions) \
            if reference is not None and self.plain else {}
        self.markers, self.anchors = {}, {}
        if self.plain:
            for m in table:
                if int(m["segment"]) != n:
                    continue
                where = reference.anchored.get(m["marker"]) \
                    if reference is not None else None
                self.markers[m["marker"]] = mk.find(
                    m, where, self.ref_positions, self.plain, self.amended)
                self.anchors[m["marker"]] = mk.anchor_in_consensus(
                    m, self.plain)

    def at(self, pos: int | None) -> dict:
        return self.alleles.get(pos, {}) if pos else {}

    def site_at(self, pos: int | None) -> dict:
        """The internal priming site of the mapping at a position."""
        if self.reference is None:
            return {"internal_site": "", "site_distance": "",
                    "site_reads": "", "site_mismatches": ""}
        return self.reference.site_at(self.ref_positions, pos)

    def on(self, pos: int | None) -> list[str]:
        return [name for name, f in self.markers.items()
                if pos and f.start is not None and f.end is not None
                and f.start < pos <= f.end]


def homopolymer(plain: str, pos: int | None) -> int:
    """The length of the run of one base the 1-based position lies in
    (1 when its neighbours differ, 0 when the position is a gap)."""
    if not pos or pos > len(plain):
        return 0
    base, lo, hi = plain[pos - 1], pos - 1, pos - 1
    while lo > 0 and plain[lo - 1] == base:
        lo -= 1
    while hi + 1 < len(plain) and plain[hi + 1] == base:
        hi += 1
    return hi - lo + 1


def near_long_gap(row: dict, diffs: list[dict]) -> bool:
    return any(d["kind"] == "long_indel" and
               abs(d["column"] - row["column"]) <= NEAR_GAP for d in diffs)


def position_row(d: dict, a: Side, b: Side, n: int, diffs: list[dict],
                 primers: dict, reads: bool) -> dict:
    """The columns of one changed position."""
    at_a, at_b = a.at(d["pos_a"]), b.at(d["pos_b"])
    row = {"segment": n, "gene": b.gene, "irma_name": b.name,
           "class": d["class"], "kind": d["kind"],
           "pos_before": d["pos_a"] or "", "pos_after": d["pos_b"] or "",
           "near_before": d["near_a"], "near_after": d["near_b"],
           "before": d["amended_a"], "after": d["amended_b"],
           "change": f"{d['amended_a']}>{d['amended_b']}",
           "depth_before": at_a.get("depth", ""),
           "depth_after": at_b.get("depth", ""),
           "agree_before": at_a.get("agree", ""),
           "agree_after": at_b.get("agree", ""),
           "alleles_before": cp.allele_text(at_a) if at_a else "",
           "alleles_after": cp.allele_text(at_b) if at_b else "",
           # the share of the reads behind each call, on both sides:
           # how marginal the change is
           "share_before_call_before": cp.fraction_of(at_a, d["amended_a"]),
           "share_after_call_before": cp.fraction_of(at_a, d["amended_b"]),
           "share_before_call_after": cp.fraction_of(at_b, d["amended_a"]),
           "share_after_call_after": cp.fraction_of(at_b, d["amended_b"]),
           "near_long_gap": "yes" if near_long_gap(d, diffs) else "no",
           # one of the two runs followed an internal deletion in this
           # segment: its consensus is that of a deletion genome there
           "segment_long_gap": "yes" if any(
               x["kind"] == "long_indel" for x in diffs) else "no",
           # an indel in a long run of one base is the error Nanopore
           # basecalling makes most often
           "homopolymer": max(homopolymer(b.plain, d["pos_b"]),
                              homopolymer(a.plain, d["pos_a"]))}
    residue = coding.residue_at(b.codons, d["pos_b"])
    if residue is None:
        residue = coding.residue_at(a.codons, d["pos_a"])
    number = a.reference.number(residue) \
        if residue is not None and a.reference is not None else None
    row |= coding.annotate(b.gene, residue, a.codons, b.codons, a.amended,
                           b.amended, number)
    row["markers"] = ",".join(dict.fromkeys(
        a.on(d["pos_a"]) + b.on(d["pos_b"])))
    row |= a.site_at(d["pos_a"])
    if reads:
        row |= rs.evidence(a.bam, a.name, d["pos_a"], d["amended_a"],
                           d["amended_b"])
        if d["pos_a"]:
            m = rs.primer_match(b.plain, d["pos_b"] or d["near_b"], primers)
            row |= m
            primer = rs.options(m["primer_base"])
            row["before_is_primer"] = "yes" if primer & rs.options(
                d["amended_a"]) else "no"
            row["after_is_primer"] = "yes" if primer & rs.options(
                d["amended_b"]) else "no"
        row["cause"] = cause(row)
    return row


def has_gap(row: dict) -> bool:
    """Whether either call of the position, or either codon read over it,
    holds a gap (an insertion or deletion of one consensus against the
    other)."""
    return any("-" in str(row.get(key) or "")
               for key in ("before", "after", "codon_before", "codon_after"))


def cause(row: dict) -> str:
    """What the evidence says the change comes from.

    'internal priming' when the position lies at an internal priming site
    of the mapping, at least MIN_THROUGH reads are primed there and carry
    the untrimmed call, and that call holds the primer's base while the
    trimmed call does not: the mechanism of an artefact such as HA I351K.
    A position where either call is a gap, or whose codon holds a gap, is
    never 'internal priming': the primer writes bases, not deletions, and a
    gap is never the primer's base, so the test of the base cannot apply;
    'more reads placed' when the reads behind the position are more
    after trimming than before, by a tenth or more, and the position is
    not at a site: trimming recovers reads IRMA did not place;
    'near a long gap' when one consensus follows a long deletion
    within NEAR_GAP columns, 'deletion genome assembled' when it does
    so elsewhere in the same segment; '' otherwise."""
    primed = row.get("call_start") if row.get("reads_start", 0) >= \
        row.get("reads_end", 0) else row.get("call_end")
    reads_primed = row.get("reads_start", 0) + row.get("reads_end", 0)
    if row.get("internal_site") and not has_gap(row) and \
            reads_primed >= rs.MIN_THROUGH and \
            rs.options(primed) & rs.options(row["before"]) and \
            row.get("before_is_primer") == "yes" and \
            row.get("after_is_primer") == "no":
        return "internal priming"
    before, after = row.get("depth_before"), row.get("depth_after")
    if isinstance(before, int) and isinstance(after, int) and before and \
            after >= 1.1 * before and not row.get("internal_site"):
        return "more reads placed"
    if row["near_long_gap"] == "yes":
        return "near a long gap"
    if row.get("segment_long_gap") == "yes":
        return "deletion genome assembled"
    return ""
