"""The rules of flucut which the classification by mapping mirrors, in
one place: the classification is compared with flucut's, so where the
two must decide alike (is a primer there, is an end terminal) they use
the same rule and the same values. When flucut changes one, only this
module follows it.

- `terminal_window`: an end whose first template base lies at most this
  many bases from the conserved terminus of its reference is terminal
  (the first template base after the terminus is at distance 0; the
  terminus is searched in the first and last `TERMINUS_REGION` bases of
  the reference, and a reference without it counts from its own first
  or last base); farther inside, it is internal.
- `error_rate`: the errors allowed in a primer, as a fraction of its
  length (bases searched: the conserved terminus, 12 or 13 bases).
- `min_truncated`: at an end of a read the outer bases of a primer can
  be missing, up to half of them, at least this many bases being left;
  the shorter primer is allowed one error less than its length allows.
- `min_edge_bases`: at the edge of a read the rest of a primer can also
  overhang the read, by up to half of what is left of it, with the
  errors allowed reduced in proportion; a match with fewer than this
  many bases inside the read is kept only at a terminal end, where
  those bases are the terminus of the segment whatever they are.
- `read_end_window`: the primer of an end begins within this many bases
  of that end of the read.
- `genome_outside`, `genome_min_outside`, `genome_max_difference`: a
  match of a primer at an internal end can be bases of the genome which
  resemble the primer. Together with the bases of the read outside it
  (up to `genome_outside`), it is taken for genome if it differs from
  the reference before the site by at most its own errors plus
  `genome_max_difference` of the bases outside; with fewer than
  `genome_min_outside` bases outside, if its own bases differ from the
  reference less than from the primer (see end_checks.py).
"""

from dataclasses import asdict, dataclass, fields, replace


@dataclass(frozen=True)
class FlucutRules:
    terminal_window: int = 10
    error_rate: float = 0.2
    min_truncated: int = 8
    min_edge_bases: int = 7
    read_end_window: int = 100
    genome_outside: int = 20
    genome_min_outside: int = 8
    genome_max_difference: float = 0.4


DEFAULT_RULES = FlucutRules()


def settings_of_rules(rules: FlucutRules) -> dict:
    """The rules as the settings of a summary."""
    return asdict(rules)


def rules_of_settings(settings: dict) -> FlucutRules:
    """The rules a classification used, from the settings of its summary
    (the defaults for those it does not name)."""
    return replace(DEFAULT_RULES, **{f.name: settings[f.name]
                                     for f in fields(FlucutRules)
                                     if f.name in settings})

# the bases at each end of a reference searched for its conserved
# terminus, and the errors allowed in it
TERMINUS_REGION = 20
TERMINUS_MAX_ERRORS = 2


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
    is left, the errors allowed reduced in proportion). A match with
    fewer than `min_edge_bases` in the read is a primer only at a
    terminal end (see amplicons.py)."""
    out: dict[int, int] = {}
    for t, k_t in truncated_forms(rules, length):
        for o in range(0, (length - t) // 2 + 1):
            q = t + o
            if q == 0:
                continue
            allowed = k_t * (length - q) // (length - t)
            out[q] = max(out.get(q, -1), allowed)
    return out


def origin_of_distance(rules: FlucutRules, distance: int) -> str:
    """terminal or internal: the origin of an end whose first template
    base lies `distance` bases inside the segment from its conserved
    terminus (negative: beyond it, in a read longer than the
    reference)."""
    return "terminal" if distance <= rules.terminal_window else "internal"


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
