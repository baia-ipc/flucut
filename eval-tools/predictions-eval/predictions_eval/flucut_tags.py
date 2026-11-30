"""What flucut said about each read, from the tags of the reads it wrote.

flucut appends tags to the titles of the reads it writes: the primers
found (`fl`, `fr`), the origin of each end (`ol`, `or`), where the bases
after a primer mapped (`ml`, `mr`), the category of the read (`ct`), the
bases removed (`tl`, `tr`) and the part of a split read (`sp`). They are
its predictions for each read (compare.py compares them with the
mapping of the same read).
"""

from amplicon_classifier.seqio import fastq_records, read_name

from .flucut_names import (CT_CATEGORIES, CT_DELETION, CT_UNPLACED,
                           DELETION, KIND_OF_ORIGIN, NO_PRIMER, NOT_LOCATED,
                           OL_INTERNAL, OL_TERMINAL, present_name, stranded)

# each end flucut calls: its name, its side, the terminus of its primer,
# and the tags of the primer found, of its origin and of where its probe
# mapped. The third is a Uni12-side primer found at the right end, where
# no Uni13-side primer is.
ENDS = (("left", "left", "12", "fl", "ol", "ml"),
        ("right", "right", "13", "fr", "or", "mr"),
        ("right_uni12", "right", "12", "ff", "of", "mf"))
POSITION_TAGS = tuple(end[5] for end in ENDS)


def load_flucut_reads(path: str, by_record: bool = False
                      ) -> dict[str, list[str]]:
    """The records of a FASTQ file written by flucut, by name of the
    original read: for each part, its kept length and its tags. With
    `by_record` each record is entered under its own name (for the
    analysis of the reads written by flucut themselves, where each part
    of a split read is a read)."""
    parts: dict[str, dict[int, list]] = {}
    for title, seq in fastq_records(path):
        name = read_name(title)
        tags = title.partition("\t")[2]
        k = 1
        if not by_record:
            if "\tjf:Z:" in "\t" + tags:
                # a flank of a read cut at a deletion junction
                # (<read>[_<part>]_j<n>): the flanks carry the tags of
                # the whole read (or part), entered once with the summed
                # length of its flanks
                name = name.rpartition("_")[0]
            if "\tsp:Z:" in "\t" + tags:
                k = _part_number(tags)
                name = name.rpartition("_")[0]
        entry = parts.setdefault(name, {}).get(k)
        if entry is None:
            parts[name][k] = [len(seq), tags]
        else:
            entry[0] += len(seq)
    return {name: [f"{n}\t{tags}" for _, (n, tags) in sorted(items.items())]
            for name, items in parts.items()}


def _part_number(tags: str) -> int:
    """The number of a part of a split read (tag sp:Z:<k>/<n>)."""
    return int(tags.rpartition("sp:Z:")[2].partition("/")[0])


def read_categories(path: str) -> dict[str, str | None]:
    """The category (tag `ct`) of each record of a FASTQ file written by
    flucut, by the name of the record."""
    out = {}
    for title, _ in fastq_records(path):
        tags = title.partition("\t")[2]
        found = ("\t" + tags).partition("\tct:Z:")[2]
        out[read_name(title)] = present_name(found.split("\t")[0]) \
            if found else None
    return out


def has_flucut_tags(path: str) -> bool:
    """Whether the first read of a FASTQ file has the tags of flucut."""
    for title, _ in fastq_records(path):
        return "\tfs:Z:" in title
    return False


def parse_part(text: str, lift: dict | None = None) -> dict:
    """A part as stored by load_flucut_reads(): the tags by name, `len`
    the kept length; `ml`, `mr`, `mf` as (reference, 0-based position,
    reverse).
    A position on a reference of `lift` (see references.position_maps())
    is given on the reference chosen for the mapping instead."""
    fields = text.split("\t")
    part: dict = {"len": int(fields[0])}
    for field in fields[1:]:
        tag, _, value = field.partition(":")
        value = value[2:]
        if tag in POSITION_TAGS:
            ref, pos, strand = value.rsplit(":", 2)
            at = int(pos) - 1
            if lift and ref in lift:
                ref, positions = lift[ref]
                at = int(positions[min(max(at, 0), len(positions) - 1)])
            part[tag] = (ref, at, strand == "-")
        elif tag in ("tl", "tr", "ni"):
            part[tag] = int(value)
        elif tag == "ct":
            part[tag] = present_name(value)
        else:
            part[tag] = value
    return part


def predicted_spans(part: dict, ref_lengths: dict[str, int]
                    ) -> tuple[str, str | None, list[tuple[int, int]]]:
    """The category and the span on its reference which flucut gives a
    read in its coverage plot: the category, the reference and the
    intervals. The span is worked out from the positions of the ends
    (`ml`, `mr`), as flucut does. The category is the one flucut wrote
    in the `ct` tag, with the strand; for reads without that tag it is
    worked out from the other tags too. A read which flucut placed by a
    probe from inside it, and the reads it places on no segment
    (CT_UNPLACED), have no tag for their position: they have no span,
    and are not located."""
    category, ref, spans = _spans_from_tags(part, ref_lengths)
    said = part.get("ct")
    if said is None:
        return category, ref, spans
    if said in CT_CATEGORIES:
        return stranded(CT_CATEGORIES[said], part.get("fs") == "-"), ref, \
            spans
    if said == CT_DELETION:
        return DELETION, ref, spans
    if said in CT_UNPLACED:
        return NOT_LOCATED, None, []
    # a fragment: placed, no 5' primer
    return (NO_PRIMER if spans else NOT_LOCATED), ref, spans


def _spans_from_tags(part: dict, ref_lengths: dict[str, int]
                     ) -> tuple[str, str | None, list[tuple[int, int]]]:
    """The category and the span of a read from the tags of its ends
    (as read-cover.c does for a read with a located end)."""
    span = part["len"]
    minus = part.get("fs") == "-"
    left, right = part.get("ml"), part.get("mr")
    both = False
    if left:
        ref, start, reverse = left
        both = right is not None and right[0] == ref
        if both:
            start, end = sorted((start, right[1]))
            end += 1
        elif reverse:
            start, end = start + 1 - span, start + 1
        else:
            end = start + span
        internal = part.get("ol") == OL_INTERNAL
    elif right:
        ref, pos, reverse = right
        start, end = (pos + 1 - span, pos + 1) if reverse else \
            (pos, pos + span)
        if "fl" not in part:
            return NO_PRIMER, ref, [(start, end)]
        if ref not in ref_lengths:
            return NOT_LOCATED, None, []
        distance = start if reverse else ref_lengths[ref] - end
        internal = distance > 60 + span // 20
    else:
        return NOT_LOCATED, None, []
    distance = end - start
    if both and distance - span > 100 and distance - span > distance / 10:
        half = span // 2
        return DELETION, ref, [(start, start + half),
                               (end - (span - half), end)]
    kind = KIND_OF_ORIGIN[OL_INTERNAL if internal else OL_TERMINAL]
    return stranded(kind, minus), ref, \
        [(start, end)]
