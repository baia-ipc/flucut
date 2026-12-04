"""The comparison of IRMA runs of one sample: read the runs, count which
reads each assembled, align each consensus to the classifier's
reference of its segment, compare the consensus of the runs after flucut
with the one before; write the summary and the report."""

import os
import time
from dataclasses import dataclass, field

from loguru import logger

from amplicon_classifier.outputs import load_classified
from amplicon_classifier.pipeline import REPORT as CLASSIFIER_REPORT
from amplicon_classifier.pipeline import write_json
from amplicon_classifier.summary import nested_counts

from . import __version__
from .consensus import compare
from .irma import irma_subtype, lift_to_references, load_irma
from .report import write_report
from .usage import count_usage

SUMMARY = "irma_summary.json"
REPORT = "irma_report.html"


@dataclass
class Config:
    classifier: str
    outdir: str
    before: str | None = None
    after: list[str] = field(default_factory=list)
    samtools: str = "samtools"
    minimap2: str = "minimap2"
    command: str = ""


def _label(path: str, sample: str) -> str:
    """A run's label: its directory name without the sample name."""
    name = os.path.basename(path.rstrip("/")).replace(sample, "")
    return name.strip("_") or "IRMA"


def _labels(paths: list[str], sample: str) -> list[str]:
    """The labels of the runs: their directory names without the sample
    name; where these are not all different (runs in directories of the
    same name, e.g. <set>/<dataset>/<run>/<barcode>), the first
    directory, from the top, in which their paths differ."""
    labels = [_label(path, sample) for path in paths]
    if len(set(labels)) == len(labels):
        return labels
    parts = [os.path.abspath(path).split(os.sep) for path in paths]
    for level in zip(*parts):
        if len(set(level)) == len(level):
            return list(level)
    return [f"{label}_{k}" for k, label in enumerate(labels, 1)]


def _changes(before, after) -> dict:
    """The consensus of each segment after flucut against before (the
    amended consensus, else the plain one)."""
    out = {}
    first = before.amended or before.consensus
    second = after.amended or after.consensus
    for gene in sorted(set(first) | set(second)):
        if gene in first and gene in second:
            out[gene] = compare(first[gene], second[gene])
        else:
            out[gene] = {"missing": "before" if gene not in first
                         else "after"}
    return out


def run(config: Config) -> dict:
    """Compare the IRMA runs of one sample; returns the summary written."""
    os.makedirs(config.outdir, exist_ok=True)
    config.classifier = os.path.abspath(config.classifier)
    classified = load_classified(config.classifier)
    sample = classified.sample
    paths = ([config.before] if config.before else []) + config.after
    if not paths:
        raise ValueError("no IRMA run given")
    runs = []
    for path, label in zip(paths, _labels(paths, sample)):
        logger.info(f"reading the IRMA results in {path}")
        runs.append(load_irma(path, config.samtools, label))
    roles = (["before"] if config.before else []) + ["after"] * \
        len(config.after)
    logger.info("counting the reads each run assembled")
    genes = {r.name: r.gene for r in classified.references}
    counts = count_usage(classified.reads_table, genes, runs)
    usage = nested_counts(counts, "irma")
    same = nested_counts(counts, "irma_segment")
    entries = []
    for run_, role in zip(runs, roles):
        lifted = lift_to_references(run_, classified.references,
                                    config.minimap2)
        entries.append({
            "label": run_.label, "role": role, "path": run_.path,
            "module": run_.module, "read_counts": run_.read_counts,
            "subtype": irma_subtype(run_.read_counts),
            "reads_by_kind": usage.get(run_.label, {}),
            "same_segment": same.get(run_.label, {}),
            "segments": {name: {k: v for k, v in info.items()
                                if k != "depth"}
                         for name, info in lifted.items()},
            "depth": {name: info["depth"] for name, info in lifted.items()
                      if info["depth"] is not None}})
    changes = {}
    if config.before:
        for run_, entry in zip(runs[1:], entries[1:]):
            changes[entry["label"]] = _changes(runs[0], run_)
    summary = {
        "format": 1, "program": "irma-before-after", "version": __version__,
        "updated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "sample": sample, "command": config.command,
        "inputs": {"classifier": config.classifier,
                   "before": config.before, "after": config.after},
        "runs": entries, "consensus_changes": changes}
    write_json(os.path.join(config.outdir, SUMMARY), summary)
    write_report(classified.summary, summary,
                 os.path.join(config.outdir, REPORT),
                 os.path.relpath(os.path.join(config.classifier,
                                              CLASSIFIER_REPORT),
                                 config.outdir))
    logger.info(f"results written to {config.outdir}")
    return summary
