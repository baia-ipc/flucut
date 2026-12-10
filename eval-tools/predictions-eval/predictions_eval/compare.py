"""The predictions of flucut for each read against the mapping of the
same read (the per-read table of amplicon-classifier): the call and the
position of each end (paired by their place in the read, see
end_pairs.py), the bases removed, the category, the number of
amplicons; and the coverage flucut predicts for the read."""

from collections import Counter

from amplicon_classifier.table import TableRead, TableUnit

from .end_pairs import flucut_ends, paired_ends
from .flucut_names import CT_OF_COVER, OL_INTERNAL
from .flucut_tags import SIDE_TAGS, flucut_end, parse_part, predicted_spans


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


def _flucut_category(part: dict, cover: str) -> str:
    """flucut's category of a part: its tag `ct`, or for outputs without
    it the category of its cover class."""
    return part.get("ct") or CT_OF_COVER.get(cover, cover)


def _right_primer(part: dict) -> str:
    """The primer flucut found at the right (3') end of a part: its tag
    (fr: Uni13 side, ff: Uni12 side), or none."""
    return flucut_end(part, "right")[0] or "none"


def _compare_unit(part: dict, category: str, unit: TableUnit,
                  single: bool, counts: Counter, trimmed: bool) -> None:
    for pair in paired_ends(part, unit, trimmed):
        counts["origin", pair.side, pair.flucut_call,
               pair.mapping_call] += 1
        counts["primer", pair.side, pair.flucut_primer or "none",
               pair.mapping.flucut_primer or "none"] += 1
        if pair.side == "right":
            # the 3' ends split by the primer the mapping finds there
            counts["origin_3p_by_primer", pair.mapping.primer or "none",
                   pair.flucut_call, pair.mapping_call] += 1
        if pair.flucut_call == pair.mapping_call == "internal":
            counts["primer_both_internal", pair.side,
                   pair.flucut_primer or "none",
                   pair.mapping.flucut_primer or "none"] += 1
        if pair.flucut_position and pair.mapping.primer:
            ref, pos, _ = pair.flucut_position
            bucket = _delta_bucket(pos - pair.mapping.pos) \
                if ref == unit.reference else "other reference"
            counts["position", pair.side, bucket] += 1
    counts["category", category, unit.category] += 1
    counts["category_by_right_primer", category, _right_primer(part),
           unit.category] += 1
    if not single or trimmed:
        return
    start, stop = unit.read_span
    first, last = unit.ends_in_read_order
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
    returns the coverage flucut predicts for it: (reference, cover class,
    from, to) intervals. `parts`: the parts of the read in the output of
    flucut (see flucut_tags.load_flucut_reads(); None: not written);
    `trimmed`: the reads mapped are those written by flucut, without
    their primers (see end_pairs.paired_ends()).

    A part and an amplicon are compared when the read has as many of
    each; otherwise its parts are counted against what the read is: not
    influenza (it does not map; its category is that of the mapping,
    unplaced_*), an amplicon joined to it which does not map, or split
    differently. The ends of such parts are counted under the side
    flucut takes them for."""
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
        cover, ref, spans = predicted_spans(part, ref_lengths)
        category = _flucut_category(part, cover)
        for side, tags in SIDE_TAGS.items():
            for _, kind, origin, mapped in tags:
                if part.get(origin) == OL_INTERNAL and mapped in part:
                    counts["flucut_site", part[mapped][0], side, kind,
                           part[mapped][1] + 1] += 1
        predicted.extend((ref, cover, a, b) for a, b in spans)
        if len(parts) == len(layout) and layout[i] is not None:
            _compare_unit(part, category, layout[i], len(parts) == 1,
                          counts, trimmed)
            continue
        if unmapped:
            other = read.category if len(parts) == 1 else truth_class
        elif len(parts) == len(layout):
            other = "joined amplicon, not influenza"
        else:
            other = "split differently"
        counts["category", category, other] += 1
        counts["category_by_right_primer", category, _right_primer(part),
               other] += 1
        end_other = truth_class if unmapped else other
        for side, _, call in flucut_ends(part):
            counts["origin", side, call, end_other] += 1
    return predicted
