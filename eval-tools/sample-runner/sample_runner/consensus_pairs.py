"""The consensus of two IRMA runs of one sample compared position by
position, over all eight segments.

The plain consensus of each run (A_<gene>*.fasta or B_<gene>*.fasta, the
bases only) are
aligned globally; this gives the columns. In each column the amended
consensus of each run (amended_consensus/*_<n>.fa, what IRMA reports:
N where fewer than MIN_CONS_SUPPORT = 50 reads agree, an IUPAC code
where a second base reaches MIN_AMBIG = 0.20) gives the call.

The alignment and the kinds of difference are those of the evaluation
studies/consensus_by_deletion_handling of this repository
(scripts/lib/align.py and compare.py), so that the positions of the two
analyses can be joined.
The alignment has affine gap costs and free end gaps; N matches any
base and an IUPAC code each of its bases.

Kinds, from the amended consensus of the run before (a) and after (b):
  substitution       two different bases (A, C, G, T)
  indel              a base on one side, a gap on the other, inside
  long_indel         the same, in a run of at least LONG_INDEL columns
                     with the gap on the same side
  length             the same at an end of the segment
  support_lost       a base before, N after
  support_gained     N before, a base after
  ambiguity_appeared a base before, an IUPAC code (not N) after
  ambiguity_gone     an IUPAC code before, a base after
  ambiguity_changed  two different IUPAC codes
  plain_only         only the plain consensus differs

Each column then gets one class, by the first rule that applies:
  segment_end   kind length (one run reaches further at an end)
  long_gap      kind long_indel (one consensus follows a long deletion)
  low_depth     N on one side, or fewer than MIN_SUPPORT reads agree
                with the call on one side
  base_changed  substitution or indel
  mixed_changed one of the ambiguity kinds
  plain_only    plain_only
"""

import csv
import glob
import os

from Bio.Align import PairwiseAligner, substitution_matrices

# the genes of the eight segments of influenza A and B (IRMA numbers the
# segments of both by the number of the segment of the virus: in B the
# first is PB1)
GENES = {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA", 7: "MP",
         8: "NS"}
GENES_B = GENES | {1: "PB1", 2: "PB2"}
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T",
         "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
BASES = set("ACGT")
LONG_INDEL = 10     # columns; a dataset can name another for an arm
MIN_SUPPORT = 50    # IRMA's MIN_CONS_SUPPORT of the FLU-minion module
MIN_AMBIG = 0.20    # IRMA's MIN_AMBIG of the FLU modules


def _aligner() -> PairwiseAligner:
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


def columns(a: str, b: str) -> list[tuple]:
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


def read_fasta(path: str) -> list[tuple[str, str]]:
    records = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                records.append([line[1:].split()[0], []])
            elif records:
                records[-1][1].append(line.upper())
    return [(n, "".join(s)) for n, s in records]


class IrmaRun:
    """One IRMA output folder (module FLU-minion). Coordinates of its
    tables and BAMs are those of the plain consensus, 1-based."""

    def __init__(self, path: str):
        self.path = path.rstrip("/")
        # influenza B runs have files B_<gene>.fasta
        self.virus = "B" if glob.glob(f"{self.path}/B_*.fasta") else "A"
        self.genes = GENES_B if self.virus == "B" else GENES

    def exists(self) -> bool:
        return os.path.isdir(self.path)

    def segment_name(self, n: int) -> str | None:
        files = sorted(glob.glob(
            f"{self.path}/{self.virus}_{self.genes[n]}*.fasta"))
        return os.path.basename(files[0])[:-6] if files else None

    def plain(self, n: int) -> str | None:
        name = self.segment_name(n)
        return read_fasta(f"{self.path}/{name}.fasta")[0][1] if name else None

    def amended(self, n: int) -> str | None:
        files = glob.glob(f"{self.path}/amended_consensus/*_{n}.fa")
        return read_fasta(files[0])[0][1] if files else None

    def bam(self, n: int) -> str | None:
        name = self.segment_name(n)
        path = f"{self.path}/{name}.bam"
        return path if name and os.path.exists(path) else None

    def alleles(self, n: int) -> dict[int, dict]:
        """Position -> {A, C, G, T counts, 'depth': bases and deletions,
        'agree': reads with the consensus base}, from tables/."""
        name = self.segment_name(n)
        out = {}
        if not name:
            return out
        cov = f"{self.path}/tables/{name}-coverage.txt"
        alle = f"{self.path}/tables/{name}-allAlleles.txt"
        if os.path.exists(cov):
            with open(cov) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    out[int(r["Position"])] = {
                        "depth": int(r["Coverage Depth"]),
                        "agree": int(r["Consensus_Count"]),
                        "deletions": int(r["Deletions"])}
        if os.path.exists(alle):
            with open(alle) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    d = out.setdefault(int(r["Position"]), {})
                    d[r["Allele"]] = int(r["Count"])
        return out


def amended_at(plain: str, amended: str) -> dict[int, str]:
    """Plain position -> amended character (aligned if the lengths
    differ, i.e. IRMA applied an insertion or a deletion)."""
    if len(plain) == len(amended):
        return {i + 1: c for i, c in enumerate(amended)}
    return {j: x for _, j, x, _ in columns(amended, plain) if j is not None}


def kind_of(a: str, b: str) -> str | None:
    if a == b:
        return None
    if a == "-" or b == "-":
        return "indel"
    if a in BASES and b in BASES:
        return "substitution"
    if b == "N":
        return "support_lost"
    if a == "N":
        return "support_gained"
    if a in BASES:
        return "ambiguity_appeared"
    if b in BASES:
        return "ambiguity_gone"
    return "ambiguity_changed"


def _nearest(positions: list) -> list:
    out, last = [], None
    for p in positions:
        last = p if p is not None else last
        out.append(last)
    first = next((p for p in positions if p is not None), None)
    return [first if p is None else p for p in out]


def _mark_long_indels(rows: list[dict], limit: int) -> None:
    i = 0
    while i < len(rows):
        if rows[i]["kind"] != "indel":
            i += 1
            continue
        side = rows[i]["pos_a"] is None
        j = i
        while (j + 1 < len(rows) and rows[j + 1]["kind"] == "indel"
               and (rows[j + 1]["pos_a"] is None) == side
               and rows[j + 1]["column"] == rows[j]["column"] + 1):
            j += 1
        if j - i + 1 >= limit:
            for k in range(i, j + 1):
                rows[k]["kind"] = "long_indel"
        i = j + 1


def compare_segment(plain_a: str, amended_a: str, plain_b: str,
                    amended_b: str, long_indel: int = LONG_INDEL
                    ) -> list[dict]:
    """The differing columns of one segment: positions in the plain
    consensus of a and b (pos_a, pos_b; None at a gap; near_a, near_b
    the closest position there), the plain and amended characters and
    the kind; a run of <long_indel> gap columns or more is a long_indel."""
    am_a, am_b = amended_at(plain_a, amended_a), amended_at(plain_b,
                                                            amended_b)
    cols = columns(plain_a, plain_b)
    both = [k for k, (i, j, _, _) in enumerate(cols)
            if i is not None and j is not None]
    first, last = (both[0], both[-1]) if both else (len(cols), -1)
    near_a = _nearest([c[0] for c in cols])
    near_b = _nearest([c[1] for c in cols])
    out = []
    for k, (i, j, x, y) in enumerate(cols):
        a = am_a.get(i, "-") if i is not None else "-"
        b = am_b.get(j, "-") if j is not None else "-"
        kind = kind_of(a, b)
        if kind == "indel" and (k < first or k > last):
            kind = "length"
        if kind is None and x != y:
            kind = "plain_only"
        if kind is None:
            continue
        out.append({"pos_a": i, "pos_b": j, "near_a": near_a[k],
                    "near_b": near_b[k], "plain_a": x, "plain_b": y,
                    "amended_a": a, "amended_b": b, "kind": kind,
                    "column": k})
    _mark_long_indels(out, long_indel)
    return out


def classify(row: dict, agree_a: int | None, agree_b: int | None) -> str:
    """The class of a differing column (module docstring); agree_* are
    the reads agreeing with the call of each run there (None at a
    gap)."""
    kind = row["kind"]
    if kind == "length":
        return "segment_end"
    if kind == "long_indel":
        return "long_gap"
    if kind in ("support_lost", "support_gained"):
        return "low_depth"
    low = [n for n in (agree_a, agree_b) if n is not None and
           n < MIN_SUPPORT]
    if low and kind != "plain_only":
        return "low_depth"
    if kind in ("substitution", "indel"):
        return "base_changed"
    if kind.startswith("ambiguity"):
        return "mixed_changed"
    return "plain_only"


def allele_text(counts: dict) -> str:
    """'A:701 C:4 G:265 T:0' for a position of the tables."""
    return " ".join(f"{b}:{counts.get(b, 0)}" for b in "ACGT")


def fraction_of(counts: dict, call: str) -> float | None:
    """Share of the reads at a position (bases only) carrying one of the
    bases of an IUPAC call."""
    total = sum(counts.get(b, 0) for b in "ACGT")
    if not total or call not in IUPAC or call == "N":
        return None
    return round(sum(counts.get(b, 0) for b in IUPAC[call]) / total, 4)
