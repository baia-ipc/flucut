"""The predictions of flucut for each read against the mapping of the
same read (the per-read table of amplicon-classifier): the origin and the
position of each end, the bases removed, the class, the number of
amplicons; and the coverage flucut predicts for the read."""

from collections import Counter

from amplicon_classifier.table import TableRead, TableUnit

from .flucut_names import OL_INTERNAL, OL_UNKNOWN
from .flucut_tags import ENDS, parse_part, predicted_spans


def _delta_bucket(delta: int) -> str:
    delta = abs(delta)
    for limit, label in ((0, "0"), (2, "1-2"), (5, "3-5"), (20, "6-20")):
        if delta <= limit:
            return label
    return ">20"


def _trim_bucket(origin: str, delta: int, terminus_len: int) -> str:
    """How the bases removed by flucut at an end compare with the primer
    found by the mapping; `delta`: removed minus non-template bases."""
    if abs(delta) <= 2:
        return "whole primer removed"
    if delta > 2:
        return "template removed"
    if origin == "terminal":
        if abs(delta + terminus_len) <= 2:
            return "terminus kept"
        if delta > -terminus_len:
            return "part of the terminus removed"
        return "tail or adapter bases left"
    return "primer bases left"


def _truth_end(unit: TableUnit, side: str, kind: str):
    """The end of the mapping which an end of flucut is compared with:
    the end with a primer of that terminus (the usual side first); for
    a Uni12-side primer at the right end, the right end alone."""
    if side == "right" and kind == "12":
        return unit.right if unit.right.kind == "12" else None
    return unit.end_of_kind(kind)


def _compare_unit(part: dict, category: str, unit: TableUnit,
                  single: bool, counts: Counter, trimmed: bool) -> None:
    for end, side, kind, found, origin, mapped in ENDS:
        said = part.get(origin, OL_UNKNOWN) if found in part \
            else "no primer"
        truth_end = _truth_end(unit, side, kind)
        if end == "right_uni12" and found not in part and truth_end is None:
            continue
        if trimmed and found in part:
            # the primer is no longer in the read: the end where flucut
            # found it is judged by its position alone
            truth_end = unit.left if side == "left" else unit.right
        truth = truth_end.origin if truth_end else "no primer"
        counts["origin", end, said, truth] += 1
        if truth_end and mapped in part:
            ref, pos, _ = part[mapped]
            bucket = _delta_bucket(pos - truth_end.pos) \
                if ref == unit.reference else "other reference"
            counts["position", end, bucket] += 1
    counts["category", category, unit.category] += 1
    if not single or trimmed:
        return
    start, stop = unit.read_span
    first, last = (unit.right, unit.left) if unit.reverse else \
        (unit.left, unit.right)
    for removed, expected, end in ((part.get("tl", 0), start, first),
                                   (part.get("tr", 0),
                                    unit.read_len - stop, last)):
        if end.primer is None:
            continue
        delta = removed - expected
        bucket = _trim_bucket(end.origin, delta, end.terminus_len)
        counts["trim", end.origin, bucket] += 1
        if bucket == "primer bases left":
            counts["primer_bases_left", min(-delta, 30)] += 1


def compare_read(parts: list[str] | None, read: TableRead,
                 ref_lengths: dict[str, int], lift: dict, counts: Counter,
                 trimmed: bool = False) -> list[tuple[str, str, int, int]]:
    """Count the agreement between the tags of a read and its mapping;
    returns the coverage flucut predicts for it: (reference, category,
    from, to) intervals. `parts`: the parts of the read in the output of
    flucut (see flucut_tags.load_flucut_reads(); None: not written);
    `trimmed`: the reads mapped are those written by flucut, without
    their primers."""
    layout, unmapped = read.layout, read.unmapped
    truth_class = "unmapped: " + unmapped if unmapped else "influenza"
    if parts is None:
        counts["written", "not written", truth_class] += 1
        return []
    counts["written", "written", truth_class] += 1
    counts["split", min(len(parts), 4), min(len(layout), 4)] += 1
    predicted = []
    for i, text in enumerate(parts):
        part = parse_part(text, lift)
        category, ref, spans = predicted_spans(part, ref_lengths)
        for _, side, kind, _, origin, mapped in ENDS:
            if part.get(origin) == OL_INTERNAL and mapped in part:
                counts["flucut_site", part[mapped][0], side, kind,
                       part[mapped][1] + 1] += 1
        predicted.extend((ref, category, a, b) for a, b in spans)
        if len(parts) == len(layout) and layout[i] is not None:
            _compare_unit(part, category, layout[i], len(parts) == 1,
                          counts, trimmed)
            continue
        if unmapped:
            other = truth_class
        elif len(parts) == len(layout):
            other = "joined amplicon, not influenza"
        else:
            other = "split differently"
        counts["category", category, other] += 1
        for end, _, _, found, origin, _ in ENDS:
            if end == "right_uni12" and found not in part:
                continue
            said = part.get(origin, OL_UNKNOWN) if found in part \
                else "no primer"
            counts["origin", end, said, other] += 1
    return predicted
