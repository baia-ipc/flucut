#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the runs of public_nanopore_a_runs
and h7_nanopore_runs, with the places of their outputs (run from the root
of the data tree)."""

import csv

SOURCES = ("code/datasets/public_nanopore_a_runs/samples.tsv",
           "code/datasets/h7_nanopore_runs/samples.tsv")
COLUMNS = ["sample", "project", "subtype", "platform", "reads_source",
           "reads_1", "flucut_dir", "irma_dir", "irma_untrimmed_dir",
           "classifier_dir", "consensus_dir"]


def runs() -> list[dict]:
    rows = {}
    for path in SOURCES:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                rows[r["sample"]] = r
    return [rows[k] for k in sorted(rows)]


def row(r: dict) -> dict:
    s = r["sample"]
    return {"sample": s, "project": r["project"],
            "subtype": r.get("subtype", ""), "platform": "nanopore",
            "reads_source": "fastq", "reads_1": r["reads_1"],
            "flucut_dir": f"processed/flucut-default/raw/public_runs/{s}",
            "irma_dir": f"processed/IRMA/flucut-default/public_runs/{s}",
            "irma_untrimmed_dir": f"processed/IRMA/raw/public_runs/{s}",
            "classifier_dir": f"analyses/amplicon-classifier/raw/public_runs/{s}",
            "consensus_dir": "analyses/consensus-tables/IRMA-flucut-default/"
                             f"public_runs/{s}"}


with open("code/datasets/public_nanopore_runs/samples.tsv", "w",
          newline="") as handle:
    out = csv.DictWriter(handle, COLUMNS, delimiter="\t")
    out.writeheader()
    out.writerows(row(r) for r in runs())
