"""The summary of a run: from the counts to the document written as JSON
(classifier_summary.json), from which the HTML report is made, and which
the comparison packages read."""

import time
from collections import Counter

import numpy as np

from . import __version__
from .ends import (CLIP_SLACK, FLANK_MAX_DIFF, MAX_OUTER_ALIGNED,
                   MIN_PRIMER, NOT_THE_PLACE, TERMINAL_MAX_ERRORS,
                   SITE_PRIMER_END, SITE_PRIMER_END_LEN, SITE_SHIFT,
                   TERMINAL_BASES, TERMINAL_BASES_PER_MISMATCH)
from .amplicons import CUT_CLASSES
from .flucut_classes import TERMINAL_WINDOW
from .primers import MAX_ERRORS
from .origins import COVER_CLASSES
from .analysis import LENGTH_BIN, LENGTH_MAX, SHORT_FRACTION
from .reference_choice import CHOICE_READS
from .references import Reference
from .seqio import revcomp
from .subtype import subtype_summary

SITE_DISTANCE = 5     # positions at most this far apart are one site
UNMAPPED_CLASSES = ("dimer", "offtarget", "one_primer", "no_primer")
MAX_SITES = 200
_IUPAC = {"R": "AG", "Y": "CT", "N": "ACGT"}


def select_counts(counts: Counter, name: str) -> dict:
    """The counts whose key begins with `name`, by the rest of the key."""
    out = {}
    for key, value in counts.items():
        if isinstance(key, tuple) and key[0] == name:
            out[key[1:] if len(key) > 2 else key[1]] = value
    return out


def nested_counts(counts: Counter, name: str) -> dict:
    """The counts of `name` as nested dictionaries with string keys."""
    out: dict = {}
    for key, value in select_counts(counts, name).items():
        keys = key if isinstance(key, tuple) else (key,)
        node = out
        for k in keys[:-1]:
            node = node.setdefault(str(k), {})
        node[str(keys[-1])] = value
    return out


def cluster_sites(positions: dict[int, int]) -> list[dict]:
    """Group positions (position: reads) at most SITE_DISTANCE apart into
    sites; the position of a site is the one with most reads."""
    sites, current = [], []
    for pos in sorted(positions):
        if current and pos - current[-1] > SITE_DISTANCE:
            sites.append(current)
            current = []
        current.append(pos)
    if current:
        sites.append(current)
    return [{"position": max(group, key=lambda p: positions[p]),
             "from": group[0], "to": group[-1],
             "reads": sum(positions[p] for p in group)} for group in sites]


def _footprint(ref: Reference, side: str, position: int, terminus: str
               ) -> tuple[str, int]:
    """The bases of the reference where the terminus part of the primer
    annealed at a site, written as the primer reads, and their mismatches
    with it."""
    size = len(terminus)
    if side == "left":
        template = ref.seq[max(0, position - 1 - size):position - 1]
    else:
        template = revcomp(ref.seq[position:position + size])
    if len(template) < size:
        return template, -1
    mismatches = sum(b not in _IUPAC.get(p, p)
                     for p, b in zip(terminus, template))
    return template, mismatches


def _sites(counts: Counter, references: list[Reference], oligos
           ) -> list[dict]:
    """Every place where amplicons begin with a primer inside a segment."""
    termini = {o.kind: o.seq[-o.terminus_len:] for o in oligos}
    groups: dict[tuple, dict[int, int]] = {}
    for (ref, side, kind, pos), n in select_counts(counts, "site").items():
        groups.setdefault((ref, side, kind), {})[pos] = n
    by_name = {r.name: r for r in references}
    sites = []
    for (ref, side, kind), positions in groups.items():
        for site in cluster_sites(positions):
            template, mismatches = _footprint(by_name[ref], side,
                                              site["position"],
                                              termini[kind])
            site.update(reference=ref, gene=by_name[ref].gene, side=side,
                        primer=kind, template=template,
                        mismatches=mismatches)
            sites.append(site)
    sites.sort(key=lambda s: -s["reads"])
    return sites


def _split_impossible(sites: list[dict], max_mismatches: int | None
                      ) -> tuple[list[dict], dict]:
    """The sites to list, and what was left out: the sites whose template
    differs from the primer terminus at more than `max_mismatches` bases,
    where the primer cannot have annealed. None lists them all. A site
    whose template is shorter than the primer (mismatches -1, at the end
    of a reference) cannot be judged and is kept."""
    if max_mismatches is None:
        return sites, {"max_mismatches": None, "sites": 0, "reads": 0}
    dropped = [s for s in sites if s["mismatches"] > max_mismatches]
    kept = [s for s in sites if s["mismatches"] <= max_mismatches]
    return kept, {"max_mismatches": max_mismatches, "sites": len(dropped),
                  "reads": sum(s["reads"] for s in dropped)}


def _histogram(bins: dict[int, int]) -> list[int]:
    if not bins:
        return []
    out = [0] * (max(bins) // LENGTH_BIN + 1)
    for start, n in bins.items():
        out[start // LENGTH_BIN] = n
    return out


def _main_length(histogram: list[int], below: int | None = None
                 ) -> int | None:
    part = histogram if below is None else \
        histogram[:max(0, -(-below // LENGTH_BIN))]
    if not part or max(part) == 0:
        return None
    return int(np.argmax(part)) * LENGTH_BIN


def _complete(counts: Counter, references: list[Reference]
              ) -> list[dict]:
    out = []
    for ref in references:
        bins = {k[1]: v for k, v in select_counts(counts, "length").items()
                if k[0] == ref.name}
        histogram = _histogram(bins)
        limit = int(SHORT_FRACTION * ref.length)
        out.append({"reference": ref.name, "gene": ref.gene,
                    "reference_length": ref.length,
                    "amplicons": counts["complete", ref.name],
                    "main_length": _main_length(histogram),
                    "short": counts["short", ref.name],
                    "short_main_length": _main_length(histogram, limit),
                    "histogram": histogram})
    return out


def _coverage(references, measured) -> dict:
    out = {}
    for i, ref in enumerate(references):
        depth = measured.depth(i)
        out[ref.name] = {"measured": {c: depth[j].tolist()
                                      for j, c in enumerate(COVER_CLASSES)}}
    return out


def _controls(counts: Counter) -> dict:
    """For each place of the search: the searches, the hits of each
    control and the middle one of them."""
    out = {}
    for context, values in nested_counts(counts, "control").items():
        found = sorted(v for k, v in values.items() if k != "searched")
        out[context] = {"searched": values.get("searched", 0),
                        "found_each": found,
                        "found": found[len(found) // 2] if found else 0}
    return out


def _top(counts: Counter, name: str, fields: tuple, n: int) -> list[dict]:
    items = sorted(select_counts(counts, name).items(), key=lambda kv: -kv[1])
    return [dict(zip(fields, key), reads=value) for key, value in items[:n]]


def _clusters(counts: Counter, name: str, fields: tuple, min_reads: int
              ) -> list[dict]:
    """Every cluster counted under `name` with at least `min_reads`, the
    largest first."""
    items = sorted(select_counts(counts, name).items(),
                   key=lambda kv: (-kv[1], kv[0]))
    return [dict(zip(fields, key), reads=value) for key, value in items
            if value >= min_reads]


def _short_parts(counts: Counter, references: list, min_length: int,
                 min_reads: int) -> dict:
    """The parts of the reads cut at their deletions that are shorter than
    `min_length` bases, as IRMA, which drops reads shorter than its
    minimum length, would see them: the amplicons with such a part, the
    parts (those between two deletions apart) and their bases for each
    reference, and the clusters of at
    least `min_reads` parts that cover the same interval (in bins of 10)."""
    by_reference = {
        ref.name: {"amplicons": counts["short_part_units", ref.name],
                   "parts": counts["short_part", ref.name],
                   "between_deletions": counts["short_part_between",
                                               ref.name],
                   "bases": counts["short_part_bases", ref.name]}
        for ref in references if counts["short_part", ref.name]}
    return {"min_length": min_length,
            "amplicons": sum(v["amplicons"] for v in by_reference.values()),
            "parts": sum(v["parts"] for v in by_reference.values()),
            "between_deletions": sum(v["between_deletions"]
                                     for v in by_reference.values()),
            "bases": sum(v["bases"] for v in by_reference.values()),
            "by_reference": by_reference,
            "clusters": _clusters(counts, "short_part_at",
                                  ("reference", "from", "to"), min_reads)}


def build_summary(config, params, references, evidence, counts, measured,
                  clusters, subtypes) -> dict:
    """`measured`: the coverage of the amplicons by category; `subtypes`:
    the subtype named by each reference of the set."""
    all_sites = _sites(counts, references, params.oligos)
    sites, unlisted = _split_impossible(all_sites,
                                        config.max_site_mismatches)
    ref_entries = []
    for ref in references:
        aligned = counts["segment_bases", ref.name, "aligned"]
        errors = counts["segment_bases", ref.name, "errors"]
        ref_entries.append({
            "name": ref.name, "description": ref.description,
            "segment": ref.segment, "gene": ref.gene, "length": ref.length,
            "terminus_12_bases": ref.t12, "terminus_13_bases": ref.t13,
            "adapted_bases": ref.adapted,
            "amplicons": counts["segment_units", ref.name],
            "identity": 1 - errors / aligned if aligned else None})
    classes = nested_counts(counts, "class")
    return {
        "format": 1, "program": "amplicon-classifier",
        "version": __version__,
        "updated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "sample": config.name, "command": config.command,
        "inputs": {"reads": config.reads, "references": config.references},
        "settings": {
            "primers": [{"name": o.name, "sequence": o.seq}
                        for o in params.oligos],
            "terminal_window": TERMINAL_WINDOW, "max_errors": MAX_ERRORS,
            "clip_slack": CLIP_SLACK, "min_primer": MIN_PRIMER,
            "max_outer_aligned": MAX_OUTER_ALIGNED,
            "flank_max_diff": FLANK_MAX_DIFF,
            "terminal_max_errors": TERMINAL_MAX_ERRORS,
            "site_primer_end": [SITE_PRIMER_END, SITE_PRIMER_END_LEN],
            "site_shift": SITE_SHIFT,
            "terminal_bases": list(TERMINAL_BASES),
            "terminal_bases_per_mismatch": TERMINAL_BASES_PER_MISMATCH,
            "not_the_place": NOT_THE_PLACE,
            "terminal_window_from": "terminus",
            "min_deletion": params.min_deletion,
            "min_part_length": params.min_part,
            "irma_config": config.irma_config,
            "irma_min_consensus_support": config.irma_min_support,
            "min_junction_reads": config.min_junction_reads,
            "min_aligned": params.min_aligned,
            "length_bin": LENGTH_BIN, "length_max": LENGTH_MAX,
            "short_fraction": SHORT_FRACTION},
        "references": ref_entries,
        "reference_choice": evidence,
        "subtype": subtype_summary(evidence, subtypes, ref_entries,
                                   min(counts["reads"], CHOICE_READS)),
        "reads": {"total": counts["reads"], "bases": counts["bases"],
                  "classes": classes,
                  "amplicons_per_read": nested_counts(counts,
                                                      "units_per_read"),
                  "junctions": nested_counts(counts, "junction"),
                  "joined_not_influenza": counts["joined_not_influenza"],
                  "unmapped_lengths": {
                      kind: _histogram({k[1]: v for k, v in select_counts(
                          counts, "unmapped_length").items()
                          if k[0] == kind})
                      for kind in UNMAPPED_CLASSES}},
        "amplicons": {"total": sum(select_counts(counts, "unit").values()),
                      "categories": nested_counts(counts, "unit"),
                      "unplaced": nested_counts(counts, "unplaced"),
                      "primers": nested_counts(counts, "unit_primers"),
                      "strand": nested_counts(counts, "unit_strand")},
        "ends": nested_counts(counts, "end"),
        "end_calls": nested_counts(counts, "end_call"),
        # side, primer, origin, errors: the ends with a primer
        "end_errors": nested_counts(counts, "end_errors"),
        "primer_search": {
            "errors": nested_counts(counts, "primer_errors"),
            "before_primer": {
                name: [[seq, n] for seq, n in sorted(
                    tails.items(), key=lambda kv: -kv[1])[:5]]
                + [["all", sum(tails.values())]]
                for name, tails in nested_counts(
                    counts, "before_primer").items()},
            "control": _controls(counts)},
        "terminal_offsets": nested_counts(counts, "terminal_offset"),
        "internal_sites": sites[:MAX_SITES],
        "internal_sites_total": len(sites),
        "internal_sites_unlisted": unlisted,
        # where amplicons begin with a primer inside a segment, listed or
        # not: (reference, side, primer, from, to)
        "internal_site_spans": [[s["reference"], s["side"], s["primer"],
                                 s["from"], s["to"]] for s in all_sites],
        "fragment_ends": _top(counts, "fragment_end",
                              ("reference", "side", "position"), 30),
        "deletions": _clusters(counts, "deletion",
                               ("reference", "from", "to"),
                               config.min_junction_reads),
        "cut_classes": {c: counts["cut_class", c] for c in CUT_CLASSES},
        "short_parts": None if params.min_part is None else _short_parts(
            counts, references, params.min_part, config.min_junction_reads),
        "complete_amplicons": _complete(counts, references),
        "coverage": _coverage(references, measured),
        "offtarget": clusters,
    }
