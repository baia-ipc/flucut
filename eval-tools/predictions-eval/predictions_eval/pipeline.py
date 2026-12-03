"""The run: read what amplicon-classifier measured for a sample and what
flucut predicted for it, compare them read by read and for the sample,
write the results."""

import dataclasses
import json
import os
from collections import Counter
from dataclasses import dataclass

from loguru import logger

from amplicon_classifier.flucut_rules import DEFAULT_RULES, FlucutRules
from amplicon_classifier.outputs import load_classified
from amplicon_classifier.pipeline import REPORT as CLASSIFIER_REPORT
from amplicon_classifier.pipeline import Coverage, write_json
from amplicon_classifier.references import load_references, position_maps
from amplicon_classifier.table import read_table

from .compare import compare_read
from .flucut_names import FLUCUT_CATEGORIES
from .flucut_summary import load_group, on_references, read_coverage
from .flucut_tags import has_flucut_tags, load_flucut_reads
from .report import write_report
from .subtype import subtype_comparison
from .summary import build_summary

SUMMARY = "predictions_summary.json"
REPORT = "predictions_report.html"
IRMA_SUMMARY = "irma_summary.json"     # of irma-before-after


@dataclass
class Config:
    classifier: str
    outdir: str
    flucut_reads: str | None = None
    flucut_summary: str | None = None
    flucut_group: str | None = None
    references: str | None = None      # default: those of the classifier
    irma: str | None = None            # output of irma-before-after
    minimap2: str = "minimap2"
    command: str = ""


def _irma_subtypes(path: str | None) -> dict[str, str | None]:
    """The subtype each IRMA run assembled, from the output directory of
    irma-before-after."""
    if not path:
        return {}
    with open(os.path.join(path, IRMA_SUMMARY)) as handle:
        runs = json.load(handle)["runs"]
    return {run["label"]: run["subtype"] for run in runs}


def _flucut_reads(config: Config, classified) -> tuple[dict | None, bool]:
    """flucut's parts of each read, and whether the reads the classifier
    mapped are those flucut wrote (then each record is its own read)."""
    if config.flucut_reads:
        logger.info(f"reading the tags of flucut from {config.flucut_reads}")
        return load_flucut_reads(config.flucut_reads), False
    reads = classified.summary["inputs"]["reads"]
    if len(reads) == 1 and has_flucut_tags(reads[0]):
        logger.info(f"reading the tags of flucut from {reads[0]}")
        return load_flucut_reads(reads[0], by_record=True), True
    return None, False


def _flucut_own_references(summary_path: str | None, known) -> list:
    """The references flucut placed the reads on (named in its summary),
    those not among `known`: their positions are lifted onto the
    classifier's references like those of the dataset's other records."""
    if not summary_path:
        return []
    with open(summary_path) as handle:
        path = (json.load(handle).get("references") or {}).get("file")
    if not path or not os.path.exists(path):
        return []
    names = {r.name for r in known}
    extra = [r for r in load_references(path) if r.name not in names]
    logger.info(f"{len(extra)} references of flucut's own set ({path})")
    return extra


def _rules(summary: dict) -> FlucutRules:
    """The rules of flucut the mapping used (its summary's settings)."""
    settings = summary["settings"]
    return dataclasses.replace(
        DEFAULT_RULES, **{k: settings[k] for k in (
            "terminal_window", "error_rate", "min_truncated",
            "min_edge_bases", "read_end_window") if k in settings})


def run(config: Config) -> dict:
    """Compare flucut with the classification of one sample; returns the
    summary written."""
    os.makedirs(config.outdir, exist_ok=True)
    config.classifier = os.path.abspath(config.classifier)
    classified = load_classified(config.classifier)
    s = classified.summary
    references = classified.references
    config.references = config.references or s["inputs"]["references"]
    all_refs = load_references(config.references)
    all_refs += _flucut_own_references(config.flucut_summary, all_refs)
    flucut, trimmed = _flucut_reads(config, classified)
    group = load_group(config.flucut_summary, config.flucut_group,
                       s["sample"]) if config.flucut_summary else None
    if flucut is None and group is None:
        raise ValueError("nothing of flucut to compare: give its reads "
                         "(-f) or its summary (-s)")
    lift = position_maps(references, all_refs, config.minimap2)
    ref_lengths = {r.name: r.length for r in all_refs}
    ref_lengths.update({r.name: r.length for r in references})
    index = {r.name: i for i, r in enumerate(references)}

    counts: Counter = Counter()
    predicted = Coverage(references, FLUCUT_CATEGORIES)
    if flucut is not None:
        logger.info("comparing the reads with the classification")
        for read in read_table(classified.reads_table):
            for ref, category, start, end in compare_read(
                    flucut.get(read.name), read, ref_lengths, lift, counts,
                    trimmed, _rules(s)):
                if ref in index:
                    predicted.add([(index[ref], category, start, end)])
                else:
                    counts["predicted_elsewhere", category] += 1
    shown = None
    if group is not None and group.get("coverage"):
        shown = on_references(read_coverage(group), references, lift)
    subtype = subtype_comparison(s["subtype"], (group or {}).get("sample"),
                                 _irma_subtypes(config.irma))
    summary = build_summary(config, classified, counts,
                            predicted if predicted.used else None, shown,
                            group, flucut is not None, trimmed, lift,
                            subtype)
    write_json(os.path.join(config.outdir, SUMMARY), summary)
    write_report(s, summary, os.path.join(config.outdir, REPORT),
                 os.path.relpath(os.path.join(config.classifier,
                                              CLASSIFIER_REPORT),
                                 config.outdir))
    logger.info(f"results written to {config.outdir}")
    return summary
