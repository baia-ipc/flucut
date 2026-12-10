"""A small comparison of a sample, as predictions-eval writes it, laid
over the classifier's example (report_example.py of amplicon-classifier),
for the tests of the report."""

import copy

from predictions_eval.subtype import subtype_comparison
from predictions_eval.summary import merge
from report_example import (LENGTH, MEASURED, example_subtype,
                            example_summary)

SAMPLE = {"segments": [{"segment": 1, "reference": "pb2b"},
                       {"segment": 4, "reference": "ha5"},
                       {"segment": 6, "reference": "na1"}]}


def example_comparison(flucut: str | None = "H5N1", ha_reads: int = 500,
                       irma: dict | None = None) -> dict:
    """flucut's subtype against the classifier's example subtype."""
    return subtype_comparison(example_subtype(ha_reads),
                              {**SAMPLE, "subtype": flucut},
                              {"IRMA": "H5N1"} if irma is None else irma)


def _coverage(scale: float) -> dict:
    predicted = {"terminal+": [100 * scale] * LENGTH,
                 "terminal-": [10 * scale] * LENGTH,
                 "internal_5p+": [0] * 200 + [40 * scale] * 200,
                 "deletion": [30 * scale] * 100 + [0] * 200
                 + [30 * scale] * 100, "not_located": [1.0] * LENGTH}
    total = [sum(v) for v in zip(*MEASURED.values())]
    said = [sum(v) for v in zip(*predicted.values())]
    return {"predicted": predicted, "agreement": {
        "measured_mean_depth": sum(total) / LENGTH,
        "predicted_mean_depth": sum(said) / LENGTH,
        "correlation": 0.99,
        "mean_absolute_difference": sum(
            abs(a - b) for a, b in zip(total, said)) / LENGTH}}


def example_predictions(scale: float = 1.0, name: str = "one") -> dict:
    """The comparison of the example sample; `scale`: the depth of
    flucut as a share of the depth measured."""
    origin = {"terminal": {"terminal": 900, "internal": 2},
              "internal": {"internal": 95},
              "not_located": {"terminal": 30, "internal": 5}}
    flucut = {
        "reads_are_flucut_output": False,
        "written": {"written": {"influenza": 1100},
                    "not written": {"unmapped: dimer": 20}},
        "split": {"1,1": 1080, "2,2": 10, "1,0": 80, "1,2": 2},
        "origin": {"left": origin, "right": copy.deepcopy(origin)},
        "scores": {},
        "position": {"left": {"0": 990, "1-2": 5, ">20": 1}},
        "category": {"terminal_5p": {"terminal_5p": 790, "deletion": 20},
                     "internal_5p": {"internal_5p": 95},
                     "deletion": {"deletion": 105},
                     "unplaced_fragment": {"terminal_5p": 10,
                                           "unplaced_fragment": 80}},
        "trim": {"internal": {"whole primer removed": 99,
                              "primer bases left": 1},
                 "terminal": {"terminus kept": 900}},
        "primer_bases_left": {"12": 1},
        "sites_only_flucut": [],
        "predicted_on_other_references": 0,
        "summary": {
            "reads": {"in": 1200, "both_primers": 1080,
                      "one_primer": 100, "no_primer": 30, "dimers": 18,
                      "split": 12, "too_short": 25},
            "ends": {"left": {"terminal": 930, "internal": 96}},
            "short_complete": 148,
            "written_by_category": {
                "terminal_5p": 870, "internal": 90, "internal_3p": 16,
                "deletion": 125, "fragment": 60, "unplaced_amplicon": 20,
                "unplaced_fragment": 10},
            "read_lengths": {"input": {"median": 400, "n50": 410}},
            "read_quality": {"input": {"median": 15.5}},
            "sequencing": {"flow_cell": "FAX00001"},
            "min_depth": 50, "complete_fraction": 0.9,
            "sample": {"segments": [{
                "segment": 4, "gene": "HA", "state": "complete",
                "median_depth": 141 * scale, "mean_depth": 146 * scale,
                "covered": 1.0, "well_covered": 1.0, "internal": 0.14,
                "internal_5p": 0.14, "internal_3p": 0.0,
                "deletion": 0.1, "minus_strand": 0.07}]}}}
    flucut["summary"]["sample"]["subtype"] = "H5N1"
    return {
        "program": "predictions-eval", "version": "0.2",
        "updated": "2026-01-01T00:00:00+0000", "sample": name,
        "command": "predictions-eval ...",
        "inputs": {"classifier": name, "flucut_reads": "trimmed.fastq.gz",
                   "flucut_summary": "flucut_summary.json",
                   "references": "refs.fasta", "irma": None},
        "flucut": flucut, "site_reads": [90],
        "complete_amplicons": {"r": {
            "amplicons": 990, "main_length": 390, "short": 148,
            "short_main_length": 190,
            "histogram": [0] * 19 + [148] + [0] * 19 + [842]}},
        "coverage": {"r": _coverage(scale)},
        "predicted_coverage_from": "summary",
        "subtype": example_comparison()}


def example_merged(scale: float = 1.0, name: str = "one") -> dict:
    """The two laid over each other, as the report reads them."""
    return merge(example_summary(name), example_predictions(scale, name))
