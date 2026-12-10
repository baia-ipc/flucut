"""The origin of the reads, in the four classes of the report of flucut,
and what the depth by origin says about a segment."""

import numpy as np

# (key, label), in the order of stacking of the coverage plots
ORIGINS = [("oth", "other"), ("full", "5′ terminal"),
           ("int", "internally primed"), ("del", "internal deletion")]
ORIGIN_LABELS = dict(ORIGINS)
# the cover classes: the bands of the coverage, flucut's (the category
# of the read, with the strand where it has one; a fragment is drawn as
# `no_primer`)
COVER_CLASSES = ["terminal+", "terminal-", "internal_5p+", "internal_5p-",
                 "internal_3p+", "internal_3p-", "no_primer", "deletion",
                 "undetermined"]
_STRANDED_KIND = {"terminal_5p": "terminal", "internal_5p": "internal_5p",
                  "internal_3p": "internal_3p"}
# the categories of the amplicons (flucut's) and the cover classes, by
# origin
MEASURED_ORIGIN = {"terminal_5p": "full", "internal_5p": "int",
                   "internal_3p": "int", "deletion": "del",
                   "fragment": "oth", "unplaced_amplicon": "oth",
                   "unplaced_fragment": "oth", "undetermined": "oth",
                   "terminal+": "full", "terminal-": "full",
                   "internal_5p+": "int", "internal_5p-": "int",
                   "internal_3p+": "int", "internal_3p-": "int",
                   "no_primer": "oth"}
MINUS = ("terminal-", "internal_5p-", "internal_3p-")
STRANDED = ("terminal+", "terminal-", "internal_5p+", "internal_5p-",
            "internal_3p+", "internal_3p-")


def cover_class(category: str, reverse: bool) -> str:
    """The cover class of an amplicon of a category and strand."""
    if category in _STRANDED_KIND:
        return _STRANDED_KIND[category] + ("-" if reverse else "+")
    return "no_primer" if category == "fragment" else category


STATE_LABELS = {"complete": "complete", "partial": "partial",
                "low": "low depth", "missing": "not found"}
STATE_STATUS = {"complete": "ok", "partial": "warn", "low": "bad",
                "missing": "bad"}
LOW_FRACTION = 0.5    # below this share of positions deep enough: low


def by_origin(profiles: dict[str, list], classes: dict[str, str]
              ) -> dict[str, np.ndarray]:
    """The depth of each origin along a reference, from the depth of
    each category (`classes`: the origin of each category)."""
    out: dict[str, np.ndarray] = {}
    for category, values in profiles.items():
        origin = classes.get(category, "oth")
        depth = np.asarray(values, dtype=float)
        out[origin] = out[origin] + depth if origin in out else depth
    return out


def depth_stats(profiles: dict[str, list], classes: dict[str, str],
                min_depth: int = 50, complete_fraction: float = 0.9,
                stranded: tuple = STRANDED, minus: tuple = MINUS) -> dict:
    """What the depth by category says about a segment, as flucut
    summarises its own estimate: the median and mean depth, the shares
    of the positions with a read and with at least `min_depth` reads,
    the shares of the depth from internally primed reads, from reads
    with an internal deletion and from the minus strand, and the state
    of the segment."""
    depth = by_origin(profiles, classes)
    total = sum(depth.values())
    bases = float(total.sum())
    if bases == 0:
        return {"state": "missing", "median_depth": 0, "mean_depth": 0.0,
                "covered": 0.0, "well_covered": 0.0, "internal": None,
                "deletion": None, "minus_strand": None}
    well = float((total >= min_depth).mean())
    on_minus = sum(float(np.sum(profiles.get(c, 0))) for c in minus)
    stranded = sum(float(np.sum(profiles.get(c, 0))) for c in stranded)
    return {
        "state": "complete" if well >= complete_fraction else
        "low" if well < LOW_FRACTION else "partial",
        "median_depth": float(np.sort(total)[len(total) // 2]),
        "mean_depth": float(total.mean()),
        "covered": float((total > 0).mean()), "well_covered": well,
        "internal": float(depth["int"].sum()) / bases
        if "int" in depth else 0.0,
        "deletion": float(depth["del"].sum()) / bases
        if "del" in depth else 0.0,
        "minus_strand": on_minus / stranded if stranded else None}


def low_intervals(profiles: dict[str, list], min_depth: int
                  ) -> list[tuple[int, int]]:
    """The intervals of a reference (0-based, end excluded) with fewer
    than `min_depth` reads."""
    total = sum(np.asarray(v, dtype=float) for v in profiles.values())
    low = np.concatenate(([0], (total < min_depth).astype(int), [0]))
    edges = np.flatnonzero(np.diff(low))
    return [(int(a), int(b)) for a, b in zip(edges[::2], edges[1::2])]


def origin_counts(counts: dict[str, int], classes: dict[str, str]
                  ) -> dict[str, int]:
    """Counts by category as counts by origin."""
    out = {key: 0 for key, _ in ORIGINS}
    for category, n in counts.items():
        out[classes.get(category, "oth")] += n
    return out
