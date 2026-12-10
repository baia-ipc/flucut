"""The summary of a comparison (predictions_summary.json): what flucut
predicted against what the mapping measured, read by read and for the
sample; and merge(), which lays it over the classifier's summary for the
report."""

import copy
import time
from collections import Counter

import numpy as np

from amplicon_classifier.flucut_classes import present_summary
from amplicon_classifier.summary import (SITE_DISTANCE, cluster_sites,
                                         nested_counts, select_counts)

from . import __version__
from .agreement import origin_scores
from .flucut_names import FLUCUT_CATEGORIES, present_name
from .flucut_summary import (present_category_counts, present_counts,
                             sample_members)


def _site_reads(counts: Counter, sites: list[dict]) -> list[int]:
    """For each site of the mapping, the reads flucut calls internally
    primed at it (within SITE_DISTANCE)."""
    said: dict[tuple, dict[int, int]] = {}
    for (ref, side, kind, pos), n in select_counts(counts,
                                                   "flucut_site").items():
        said.setdefault((ref, side, kind), {})[pos] = n
    out = []
    for site in sites:
        flucut = said.get((site["reference"], site["side"], site["primer"]),
                          {})
        out.append(sum(n for p, n in flucut.items()
                       if site["from"] - SITE_DISTANCE <= p
                       <= site["to"] + SITE_DISTANCE))
    return out


def _flucut_only_sites(counts: Counter, spans: list[list]) -> list[dict]:
    """The sites of flucut with no site of the mapping within
    SITE_DISTANCE; `spans`: every site of the mapping, listed or not
    (reference, side, primer, from, to)."""
    groups: dict[tuple, dict[int, int]] = {}
    for (ref, side, kind, pos), n in select_counts(counts,
                                                   "flucut_site").items():
        groups.setdefault((ref, side, kind), {})[pos] = n
    measured: dict[tuple, list[tuple[int, int]]] = {}
    for ref, side, primer, start, end in spans:
        measured.setdefault((ref, side, primer), []).append(
            (start - SITE_DISTANCE, end + SITE_DISTANCE))
    out = []
    for (ref, side, kind), positions in groups.items():
        spans = measured.get((ref, side, kind), [])
        for site in cluster_sites(positions):
            if not any(a <= site["position"] <= b for a, b in spans):
                site.update(reference=ref, end=side, primer=kind)
                out.append(site)
    out.sort(key=lambda s: -s["reads"])
    return out


def _complete(references, group: dict | None, lift: dict) -> dict:
    """The complete amplicons flucut reports, by reference chosen."""
    said = {lift[g["group"]][0] if g["group"] in lift else g["group"]: g
            for g in (group or {}).get("complete_amplicons", [])}
    return {ref.name: {k: said[ref.name][k] for k in (
                "amplicons", "main_length", "short", "short_main_length",
                "histogram")} if ref.name in said else None
            for ref in references}


def _coverage(classified: dict, references, predicted, shown) -> dict:
    out = {}
    for i, ref in enumerate(references):
        measured = classified["coverage"][ref.name]["measured"]
        depth = np.array(list(measured.values()))
        entry = {"predicted": None, "agreement": None}
        pred = None
        if shown is not None:
            if ref.name in shown:
                pred = np.array([shown[ref.name].get(c, [0] * ref.length)
                                 for c in FLUCUT_CATEGORIES])
        elif predicted is not None:
            pred = predicted.depth(i)
        if pred is not None:
            entry["predicted"] = {c: pred[j].tolist()
                                  for j, c in enumerate(FLUCUT_CATEGORIES)}
            a, b = depth.sum(axis=0), pred.sum(axis=0)
            r = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and \
                b.std() > 0 else None
            entry["agreement"] = {
                "measured_mean_depth": float(a.mean()),
                "predicted_mean_depth": float(b.mean()),
                "correlation": r,
                "mean_absolute_difference": float(np.abs(a - b).mean())}
        out[ref.name] = entry
    return out


def build_summary(config, classified, counts: Counter, predicted, shown,
                  group: dict | None, has_reads: bool, trimmed_input: bool,
                  lift: dict, subtype: dict) -> dict:
    """`predicted`: the coverage rebuilt from the tags of flucut (or
    None); `shown`: the coverage of its summary (or None), which is
    preferred; `lift`: the position maps of flucut's references onto
    those chosen by the classifier."""
    s = classified.summary
    origin = nested_counts(counts, "origin")
    flucut = {
        "reads_are_flucut_output": trimmed_input,
        "written": nested_counts(counts, "written"),
        "split": {f"{f},{t}": n
                  for (f, t), n in select_counts(counts, "split").items()},
        "origin": origin,
        "scores": origin_scores(origin),
        "position": nested_counts(counts, "position"),
        "primer": nested_counts(counts, "primer"),
        # the 3' ends by the mapping's primer (Uni13, Uni12, none), and
        # the primers of the ends both call internal
        "origin_3p_by_primer": nested_counts(counts, "origin_3p_by_primer"),
        "scores_3p_by_primer": origin_scores(
            nested_counts(counts, "origin_3p_by_primer")),
        "primer_both_internal": nested_counts(counts,
                                              "primer_both_internal"),
        "category": nested_counts(counts, "category"),
        # the same by the primer flucut found at the right end (fr, ff,
        # none)
        "category_by_right_primer": nested_counts(
            counts, "category_by_right_primer"),
        "trim": nested_counts(counts, "trim"),
        "primer_bases_left": {str(k): v for k, v in sorted(
            select_counts(counts, "primer_bases_left").items())},
        "sites_only_flucut": _flucut_only_sites(
            counts, s["internal_site_spans"])[:50],
        "predicted_on_other_references": sum(
            select_counts(counts, "predicted_elsewhere").values()),
        "summary": None if group is None else sample_members(group)} \
        if has_reads or group is not None else None
    return {
        "format": 1, "program": "predictions-eval", "version": __version__,
        "updated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "sample": s["sample"], "command": config.command,
        "inputs": {"classifier": config.classifier,
                   "flucut_reads": config.flucut_reads,
                   "flucut_summary": config.flucut_summary,
                   "references": config.references, "irma": config.irma},
        "flucut": flucut,
        "site_reads": _site_reads(counts, s["internal_sites"]),
        "complete_amplicons": _complete(classified.references, group, lift),
        "coverage": _coverage(s, classified.references, predicted, shown),
        "predicted_coverage_from": "summary" if shown is not None else
        "tags" if predicted is not None else None,
        "subtype": subtype}


def present_comparison(flucut: dict) -> None:
    """Give the categories of the member `flucut` of a summary of the
    comparison, which flucut and the mapping both name, their present
    names (flucut_names.STORED_NAMES): the rows and the columns of
    `category` and the counts by category of flucut's own summary."""
    table = flucut.get("category")
    if table:
        flucut["category"] = {}
        for said, row in table.items():
            into = flucut["category"].setdefault(present_name(said), {})
            for truth, n in present_counts(row).items():
                into[truth] = into.get(truth, 0) + n
    if flucut.get("summary"):
        present_category_counts(flucut["summary"])


def merge(classified: dict, predictions: dict) -> dict:
    """The classifier's summary with the comparison laid over it: the
    members `flucut` and `predictions_subtype`, and, next to what was
    measured, the predicted coverage, its agreement, flucut's complete
    amplicons and its reads at each site."""
    s = copy.deepcopy(classified)
    present_summary(s)
    s["flucut"] = copy.deepcopy(predictions["flucut"])
    present_comparison(s["flucut"])
    s["predictions"] = {k: predictions[k] for k in (
        "program", "version", "updated", "command", "inputs",
        "predicted_coverage_from")}
    s["predictions_subtype"] = predictions["subtype"]
    for name, entry in predictions["coverage"].items():
        s["coverage"][name].update(entry)
    for c in s["complete_amplicons"]:
        c["flucut"] = predictions["complete_amplicons"].get(c["reference"])
    for site, n in zip(s["internal_sites"], predictions["site_reads"]):
        site["flucut_reads"] = n
    return s
