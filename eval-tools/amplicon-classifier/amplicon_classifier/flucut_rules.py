"""The rules of flucut which the classification by mapping mirrors, in
one place: the classification is compared with flucut's, so where the
two must decide alike (is a primer there, is an end terminal) they use
the same rule and the same values. When flucut changes one, only this
module follows it.

- `terminal_window`: an end whose first template base lies within this
  many bases of the conserved terminus of its segment is terminal
  (counted from the terminus: the first template base after it is at
  distance 0); farther inside, it is internal.
- `error_rate`: the errors allowed in a primer, as a fraction of its
  length (bases searched: the conserved terminus, 12 or 13 bases).
- `min_truncated`: at an end of a read the outer bases of a primer can
  be missing, up to half of them, at least this many bases being left;
  the shorter primer is allowed one error less than its length allows.
- `min_edge_bases`: at the edge of a read the rest of a primer can also
  overhang the read, by up to half of its length, with the errors
  allowed reduced in proportion; at least this many of its bases must
  lie inside the read.
- `read_end_window`: the primer of an end begins within this many bases
  of that end of the read.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class FlucutRules:
    terminal_window: int = 10
    error_rate: float = 0.2
    min_truncated: int = 8
    min_edge_bases: int = 7
    read_end_window: int = 100


DEFAULT_RULES = FlucutRules()


def max_errors(rules: FlucutRules, length: int) -> int:
    """The errors allowed in `length` bases of a primer (flucut's
    amplicon_max_errors_of() for a fraction)."""
    return max(0, int(rules.error_rate * length))


def truncated_forms(rules: FlucutRules, length: int
                    ) -> list[tuple[int, int]]:
    """The forms of a primer of `length` bases searched at an end of a
    read: (outer bases missing, errors allowed), the whole primer first
    (flucut's amplicon_missing_costs(), skip costs)."""
    shortest = min(max((length + 1) // 2, rules.min_truncated), length)
    forms = [(0, max_errors(rules, length))]
    for t in range(1, length - shortest + 1):
        forms.append((t, max(0, max_errors(rules, length - t) - 1)))
    return forms


def edge_errors(rules: FlucutRules, length: int) -> dict[int, int]:
    """The errors allowed in a primer whose `q` outer bases lie beyond
    the edge of a read, by `q` (flucut's edge costs: `t` bases missing
    as in truncated_forms(), the rest of the overhang up to half of what
    is left, the errors allowed reduced in proportion), for the `q` which
    leave at least `min_edge_bases` in the read."""
    out: dict[int, int] = {}
    for t, k_t in truncated_forms(rules, length):
        for o in range(0, (length - t) // 2 + 1):
            q = t + o
            if q == 0 or length - q < rules.min_edge_bases:
                continue
            allowed = k_t * (length - q) // (length - t)
            out[q] = max(out.get(q, -1), allowed)
    return out


def origin_of_distance(rules: FlucutRules, distance: int) -> str:
    """terminal or internal: the origin of an end whose first template
    base lies `distance` bases inside the segment from its conserved
    terminus (negative: beyond it, in a read longer than the
    reference)."""
    return "terminal" if distance < rules.terminal_window else "internal"


def flucut_primer_tag(side: str, kind: str) -> str | None:
    """The tag with which flucut names the primer at an end: fl (a
    Uni12-side primer at the left end), fr (a Uni13-side primer at the
    right end), ff (a Uni12-side primer at the right end, which primed
    the 3' end on the other strand); None for no primer (`kind` none),
    or a Uni13-side primer at the left end, which flucut does not search
    there. `kind`: 12, 13 or none."""
    if side == "left":
        return "fl" if kind == "12" else None
    return {"13": "fr", "12": "ff"}.get(kind)


def end_call(side: str, kind: str, origin: str | None) -> str:
    """The call of an end in flucut's terms: the origin of its primer
    (terminal, internal, not_located), or `no primer`."""
    return origin if flucut_primer_tag(side, kind) and origin \
        else "no primer"
