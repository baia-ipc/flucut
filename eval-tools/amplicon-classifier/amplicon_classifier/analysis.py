"""Analysis of batches of mapped reads (run in worker processes).

Everything counted is a key of one Counter, so that the results of the
batches are merged by adding them. The keys are tuples whose first item
names the count (see process_batch()).
"""

from collections import Counter
from dataclasses import dataclass, field

from .amplicons import Params, Unit, build_units
from .flucut_classes import TERMINAL_WINDOW
from .unmapped import Unmapped, classify_unmapped
from .mapping import parse_record
from .origins import cover_class
from .references import Reference

LENGTH_BIN = 10
LENGTH_MAX = 4000
SHORT_FRACTION = 0.9

_state: dict = {}


@dataclass
class BatchResult:
    counts: Counter = field(default_factory=Counter)
    # coverage intervals: (reference index, cover class, from, to)
    coverage: list[tuple[int, str, int, int]] = field(default_factory=list)
    rows: list[str] = field(default_factory=list)
    # reads not mapped which begin with a 12 primer: (first template
    # bases, template length, both primers, template)
    offtarget: list[tuple[str, int, bool, str]] = field(default_factory=list)


def init_worker(references: list[Reference], params: Params) -> None:
    _state["refs"] = {r.name: r for r in references}
    _state["index"] = {r.name: i for i, r in enumerate(references)}
    _state["params"] = params


def _end_text(end) -> str:
    if end.hit is None:
        return f"{end.pos + 1}\t.\t.\t{end.origin or '.'}\t{end.distance}"
    return f"{end.pos + 1}\t{end.hit.oligo.name}\t{end.hit.errors}" \
           f"\t{end.origin}\t{end.distance}"


def _count_end(counts: Counter, unit: Unit, side: str) -> None:
    end = unit.left if side == "left" else unit.right
    ref = unit.ref
    counts["end", side, end.kind, end.origin or "no primer"] += 1
    counts["end_call", side, end.call] += 1
    counts["control", "at an alignment boundary", "searched"] += 1
    for i, found in enumerate(end.control):
        counts["control", "at an alignment boundary", f"found {i}"] += found
    if end.hit is None:
        if end.distance > TERMINAL_WINDOW:
            counts["fragment_end", ref.name, side, end.pos + 1] += 1
        return
    counts["primer_errors", end.hit.oligo.name, end.hit.errors] += 1
    counts["end_errors", side, end.hit.oligo.name, end.origin,
           end.hit.errors] += 1
    if len(end.before) == _state["params"].tail_len:
        counts["before_primer", end.hit.oligo.name, end.before] += 1
    if end.origin == "internal":
        counts["site", ref.name, side, end.kind, end.pos + 1] += 1
    elif end.origin == "terminal":
        expected = ref.first_template if side == "left" else \
            ref.last_template
        counts["terminal_offset", side, end.pos - expected] += 1


def _count_unit(result: BatchResult, name: str, k: int, n: int,
                unit: Unit, parts: str) -> None:
    counts, ref = result.counts, unit.ref
    category = unit.category
    counts["unit", category] += 1
    counts["segment_units", ref.name] += 1
    counts["segment_bases", ref.name, "aligned"] += unit.aligned
    counts["segment_bases", ref.name, "errors"] += unit.errors
    counts["unit_primers", unit.n_primers] += 1
    counts["unit_strand", "-" if unit.reverse else "+"] += 1
    _count_end(counts, unit, "left")
    _count_end(counts, unit, "right")
    length = unit.template_len
    if unit.left.kind == "12" and unit.right.kind == "13":
        counts["complete", ref.name] += 1
        counts["length", ref.name,
               min(length, LENGTH_MAX) // LENGTH_BIN * LENGTH_BIN] += 1
        if length < SHORT_FRACTION * ref.length:
            counts["short", ref.name] += 1
    for start, end in unit.deletions:
        counts["deletion", ref.name, start // 10 * 10, end // 10 * 10] += 1
    min_part = _state["params"].min_part
    short = unit.short_parts(min_part)
    cut = unit.cut_class(min_part)
    counts["cut_class", cut] += 1
    if short:
        counts["short_part_units", ref.name] += 1
    for start, end, between in short:
        counts["short_part", ref.name] += 1
        counts["short_part_between", ref.name] += between
        counts["short_part_bases", ref.name] += end - start
        counts["short_part_at", ref.name, start // 10 * 10,
               end // 10 * 10] += 1
    index = _state["index"][ref.name]
    cover = cover_class(category, unit.reverse)
    for start, end in unit.blocks:
        result.coverage.append((index, cover, start, end))
    deletions = ",".join(f"{a + 1}-{b}" for a, b in unit.deletions) or "."
    identity = 1 - unit.errors / unit.aligned if unit.aligned else 0
    start, stop = unit.read_span
    result.rows.append(
        f"{name}\t{k}\t{n}\t{unit.read_len}\t{ref.name}"
        f"\t{'-' if unit.reverse else '+'}\t{_end_text(unit.left)}"
        f"\t{_end_text(unit.right)}\t{length}\t{deletions}\t{category}"
        f"\t.\t{identity:.4f}\t{start + 1}\t{stop}\t{parts}"
        f"\t{cut}\n")


def _count_unmapped(result: BatchResult, name: str, seq: str,
                    found: Unmapped) -> None:
    counts = result.counts
    counts["control", "at the end of a read not mapped", "searched"] += 2
    for i, n in enumerate(found.controls):
        counts["control", "at the end of a read not mapped",
               f"found {i}"] += n
    counts["unmapped_length", found.kind,
           min(found.template_len, LENGTH_MAX) // LENGTH_BIN
           * LENGTH_BIN] += 1
    if found.template and len(found.template) >= 24:
        result.offtarget.append((found.template[:24], len(found.template),
                                 found.kind == "offtarget",
                                 found.template))
    result.rows.append(f"{name}\t0\t0\t{len(seq)}\t.\t." + "\t." * 10
                       + f"\t{found.template_len}\t.\t{found.category}"
                       f"\t{found.kind}\t.\t.\t.\t.\t.\n")


def _layout(units: list[Unit], layout: list[Unit | None]) -> str:
    """The amplicons of a read in its order, as the column `parts` of the
    per-read table: unit numbers, x for one which does not map."""
    number = {id(unit): k for k, unit in enumerate(units, 1)}
    return ",".join(str(number[id(u)]) if u is not None else "x"
                    for u in layout)


def process_batch(batch: list[tuple[str, list[str]]]) -> BatchResult:
    """Analyse the reads of a batch: for each, its name and its SAM
    records."""
    refs, params = _state["refs"], _state["params"]
    result = BatchResult()
    counts = result.counts
    for name, lines in batch:
        alignments, seq = [], ""
        for line in lines:
            _, aln, seq = parse_record(line)
            if aln is not None:
                alignments.append(aln)
        units, junctions, layout = build_units(alignments, refs, params)
        counts["reads"] += 1
        counts["bases"] += len(seq)
        if units:
            counts["class", "influenza"] += 1
            counts["units_per_read", min(len(units), 4)] += 1
            if None in layout:
                counts["joined_not_influenza"] += 1
            for junction in junctions:
                counts["junction", junction] += 1
            parts = _layout(units, layout)
            for k, unit in enumerate(units, 1):
                _count_unit(result, name, k, len(units), unit, parts)
        else:
            unmapped = classify_unmapped(seq, params, list(refs.values()))
            counts["class", unmapped.kind] += 1
            counts["unplaced", unmapped.category] += 1
            _count_unmapped(result, name, seq, unmapped)
    return result
