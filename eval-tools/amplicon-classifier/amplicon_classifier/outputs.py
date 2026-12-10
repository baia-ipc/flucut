"""The output directory of amplicon-classifier, as the comparison
packages read it: the summary, the references the reads were mapped to,
and the per-read table."""

import json
import os
from dataclasses import dataclass

from .flucut_classes import present_summary
from .pipeline import READS, REFERENCES, SUMMARY
from .references import Reference, load_references


@dataclass
class Classified:
    """The results of amplicon-classifier for one sample."""
    path: str
    summary: dict
    references: list[Reference]

    @property
    def reads_table(self) -> str:
        return os.path.join(self.path, READS)

    @property
    def sample(self) -> str:
        return self.summary["sample"]


def load_classified(path: str) -> Classified:
    """The results in an output directory of amplicon-classifier."""
    for name in (SUMMARY, REFERENCES, READS):
        if not os.path.exists(os.path.join(path, name)):
            raise ValueError(f"{path}: no {name}; not an output directory "
                             "of amplicon-classifier?")
    with open(os.path.join(path, SUMMARY)) as handle:
        summary = json.load(handle)
    present_summary(summary)
    references = load_references(os.path.join(path, REFERENCES))
    by_name = {r["name"]: r for r in summary["references"]}
    for ref in references:
        ref.adapted = by_name[ref.name]["adapted_bases"]
    return Classified(path, summary, references)
