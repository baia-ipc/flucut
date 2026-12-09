#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the runs of public_nanopore_a_runs
and h7_nanopore_runs, with the places of their outputs (run from the root
of the data tree)."""

import csv

SOURCES = ("code/datasets/public_nanopore_a_runs/samples.tsv",
           "code/datasets/h7_nanopore_runs/samples.tsv")
# the host of the runs of other laboratories, where the sheets give it
SOURCES_OF_HOSTS = ("code/datasets/public_runs_non_h5n1/samples.tsv",)
COLUMNS = ["sample", "project", "subtype", "group", "platform",
           "reads_source", "reads_1", "flucut_dir", "irma_dir",
           "irma_untrimmed_dir", "classifier_dir", "consensus_dir"]


def hosts() -> dict:
    out = {}
    for path in SOURCES_OF_HOSTS:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                out[r["sample"]] = r["source"]
    return out


def group(subtype: str, source: str) -> str:
    """H5Nx (any H5); Seasonal (a human H1N1 or H3N2 run); Animal-nonH5
    (the others: a host that is not human, or, where no host is recorded,
    a subtype that does not circulate in people: an inference)."""
    if subtype.startswith("H5"):
        return "H5Nx"
    if source.startswith("Human") or (not source and
                                      subtype in ("H1N1", "H3N2")):
        return "Seasonal"
    return "Animal-nonH5"


def runs() -> list[dict]:
    rows = {}
    for path in SOURCES:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                rows[r["sample"]] = r
    return [rows[k] for k in sorted(rows)]


def row(r: dict, source: dict) -> dict:
    s = r["sample"]
    return {"sample": s, "project": r["project"],
            "subtype": r.get("subtype", ""),
            "group": group(r.get("subtype", ""), source.get(s, "")),
            "platform": "nanopore",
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
    source = hosts()
    out.writerows(row(r, source) for r in runs())
