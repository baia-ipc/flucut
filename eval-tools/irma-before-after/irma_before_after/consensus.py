"""The consensus of one IRMA run against that of another, segment by
segment: the differences after a global alignment of the two (align.py:
a deletion is one gap, N and a mixed-base code match the bases they
stand for)."""

from .align import IUPAC, columns


def _uncertain(a: str, b: str) -> str | None:
    """How a column changes between a call and one that stands for more
    or fewer bases: a mixed-base code or an N appears or disappears."""
    bases_a, bases_b = set(IUPAC.get(a, a)), set(IUPAC.get(b, b))
    if bases_a < bases_b:
        return "n_appeared" if b == "N" else "code_appeared"
    if bases_b < bases_a:
        return "n_removed" if a == "N" else "code_removed"
    return None


def compare(first: str, second: str) -> dict:
    """The differences of `second` from `first`: bases substituted
    (substitutions), bases only in one (inserted, deleted, as runs and
    as bases), and the columns where a mixed-base code or an N appears
    or disappears (code_appeared, code_removed, n_appeared, n_removed)."""
    first, second = first.upper(), second.upper()
    out = {"length_first": len(first), "length_second": len(second),
           "substitutions": 0, "inserted_bases": 0, "deleted_bases": 0,
           "insertions": 0, "deletions": 0, "code_appeared": 0,
           "code_removed": 0, "n_appeared": 0, "n_removed": 0,
           "n_first": first.count("N"), "n_second": second.count("N")}
    gap = None
    for _, _, a, b in columns(first, second):
        kind = None
        if a == "-":
            kind = "inserted"
        elif b == "-":
            kind = "deleted"
        elif a != b:
            out[_uncertain(a, b) or "substitutions"] += 1
        if kind:
            out[kind + "_bases"] += 1
            if kind != gap:
                out["insertions" if kind == "inserted" else "deletions"] += 1
        gap = kind
    return out
