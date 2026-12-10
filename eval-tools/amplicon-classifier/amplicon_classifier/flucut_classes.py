"""The classes of read ends and amplicons as flucut defines them: their
names, where the terminal window is measured, what a deletion read is,
and flucut's precedence between amplicon classes. The classifier shares
these definitions with flucut so that the two compare name by name; how
it detects primers and places ends is its own (see ends.py).
"""

# an end whose first template base lies at most this many bases inside
# the segment from its conserved terminus is terminal (the base right
# after the terminus is at distance 0); farther inside, internal
TERMINAL_WINDOW = 10
# a read lacking at least this many bases of the reference has an
# internal deletion (flucut's smallest junction)
MIN_DELETION = 80
# the conserved terminus is searched in this many bases at each end of a
# reference record, with at most this many errors; a record without it
# counts the window from its own first or last base
TERMINUS_REGION = 20
TERMINUS_MAX_ERRORS = 2

# the calls of an end: the place of its primer, no primer, or not
# decided by the mapping (see ends.py)
UNDETERMINED = "undetermined"
END_CALLS = ("terminal", "internal", "no primer", UNDETERMINED)
# the categories of an amplicon: flucut's (its tag `ct`), in its order of
# precedence, then the one of an amplicon the mapping cannot classify
CATEGORIES = ["terminal_5p", "internal_5p", "internal_3p", "deletion",
              "fragment", "unplaced_amplicon", "unplaced_fragment",
              UNDETERMINED]
# other spellings of a category in stored tables and summaries, with its
# present name
STORED_CATEGORIES = {"full": "terminal_5p"}


def present_category(name: str) -> str:
    """The present name of a category, whichever spelling a stored table
    or summary has."""
    return STORED_CATEGORIES.get(name, name)


def present_summary(summary: dict) -> None:
    """Give the categories counted in a summary of the classifier
    (amplicons.categories) their present names."""
    counts = (summary.get("amplicons") or {}).get("categories")
    if counts:
        out: dict = {}
        for name, n in counts.items():
            name = present_category(name)
            out[name] = out.get(name, 0) + n
        summary["amplicons"]["categories"] = out


def place_of_distance(distance: int) -> str:
    """terminal or internal: the place of an end whose first template
    base lies `distance` bases inside the segment from its terminus."""
    return "terminal" if distance <= TERMINAL_WINDOW else "internal"


def flucut_primer_tag(side: str, kind: str) -> str | None:
    """flucut's tag of the primer at an end: fl (Uni12 at the left end),
    fr (Uni13 at the right end), ff (Uni12 at the right end, facing the
    3' end); None for no primer or a Uni13 primer at the left end, which
    flucut does not search there. `kind`: 12, 13 or none."""
    if side == "left":
        return "fl" if kind == "12" else None
    return {"13": "fr", "12": "ff"}.get(kind)


def end_call(side: str, kind: str, origin: str | None) -> str:
    """The call of an end in flucut's terms: undetermined, the place of
    its primer (terminal, internal), or no primer."""
    if origin == UNDETERMINED:
        return UNDETERMINED
    return origin if flucut_primer_tag(side, kind) and origin \
        else "no primer"


def category(deletion: bool, left: str, right: str) -> str:
    """flucut's category of an amplicon from its deletion and the calls
    of its 5' (left) and 3' (right) ends, by flucut's precedence;
    undetermined where the end that decides is undetermined."""
    if deletion:
        return "deletion"
    for call, internal in ((left, "internal_5p"), (right, "internal_3p")):
        if call == UNDETERMINED:
            return UNDETERMINED
        if call == "internal":
            return internal
    return "terminal_5p" if left == "terminal" else "fragment"
