"""The differences between two consensus sequences of one segment.

Two arms of a comparison (IRMA on the reads as sequenced and on the
reads flucut wrote, say) give two consensus sequences. They are aligned
with the rules of `align` (one gap for an internal deletion, free end
gaps, an N or an IUPAC code compatible with the base it faces), and a
difference is a column of the alignment where the two bases are not
compatible, or one sequence has a gap. Bases present in one sequence
only at an end are counted apart (`ends`), as they say where the
consensus starts and stops, not what it calls.
"""

from .align import IUPAC, columns

END_KEYS = ("start_only_first", "start_only_second",
            "end_only_first", "end_only_second")


def compatible(x, y):
    """Whether two bases may be the same base: equal, or sharing one of
    the bases an IUPAC code stands for (N: any)."""
    return bool(set(IUPAC.get(x, x)) & set(IUPAC.get(y, y)))


def compare_arms(first, second, ends_as_differences=False):
    """(ends, differences) of the second sequence against the first.

    ends: the bases present at the start or the end of one sequence only,
    with the keys of END_KEYS. differences: (position in the first
    sequence, 1-based, base of the first, base of the second, kind), kind
    being substitution, deletion (a base of the first missing from the
    second) or insertion (bases only in the second, at the position of
    the base before). With ends_as_differences the gaps at the ends are
    listed as deletions and insertions too."""
    cols = columns(first, second)
    aligned = [k for k, (_, _, x, y) in enumerate(cols)
               if x != "-" and y != "-"]
    first_col, last_col = (aligned[0], aligned[-1]) if aligned else (0, -1)
    ends = dict.fromkeys(END_KEYS, 0)
    diffs, pos = [], 0
    for k, (i, _, x, y) in enumerate(cols):
        if i is not None:
            pos = i
        inside = first_col <= k <= last_col
        if x != "-" and y != "-":
            if not compatible(x, y):
                diffs.append((pos, x, y, "substitution"))
            continue
        kind = "deletion" if y == "-" else "insertion"
        if inside or ends_as_differences:
            diffs.append((pos, x, y, kind))
        if not inside:
            side = "start" if k < first_col else "end"
            ends["%s_only_%s" % (side, "first" if y == "-" else "second")] += 1
    return ends, diffs
