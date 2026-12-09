#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the runs of public_illumina_a_runs,
with the places of their outputs (run from the root of the data tree)."""

import csv

SOURCE = "code/datasets/public_illumina_a_runs/samples.tsv"
# the host of the runs of other laboratories, where the sheets give it
HOSTS = "code/datasets/public_runs_non_h5n1/samples.tsv"
COLUMNS = ["sample", "project", "subtype", "group", "platform",
           "reads_source",
           "reads_1", "reads_2", "flucut_options", "flucut_dir", "irma_dir",
           "irma_untrimmed_dir", "consensus_dir", "references_path"]


def runs() -> list[dict]:
    with open(SOURCE, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return sorted(rows, key=lambda r: r["sample"])


def hosts() -> dict:
    with open(HOSTS, newline="") as handle:
        return {r["sample"]: r["source"]
                for r in csv.DictReader(handle, delimiter="\t")}


def group(subtype: str, source: str) -> str:
    """H5Nx (any H5); Seasonal (a human H1N1 or H3N2 run); Animal-nonH5
    (the others: swine or duck)."""
    if subtype.startswith("H5"):
        return "H5Nx"
    if source.startswith("Human"):
        return "Seasonal"
    return "Animal-nonH5"


def row(r: dict, source: dict) -> dict:
    s = r["sample"]
    return {"sample": s, "project": r["project"], "subtype": r["subtype"],
            "group": group(r["subtype"], source.get(s, "")),
            "platform": "illumina", "reads_source": "fastq",
            "reads_1": r["reads_1"], "reads_2": r["reads_2"],
            "flucut_options": r["flucut_options"],
            "flucut_dir": f"processed/flucut-default/raw/public_runs/{s}",
            "irma_dir": f"processed/IRMA/flucut-default/public_runs/{s}",
            "irma_untrimmed_dir": f"processed/IRMA/raw/public_runs/{s}",
            "consensus_dir": "analyses/consensus-tables/IRMA-flucut-default/"
                             f"public_runs/{s}",
            # the references chosen from the reads (the classifier does
            # not handle paired reads)
            "references_path": "results/processing/sample-runner/raw/"
                               f"public_illumina_arm_runs/{s}/alignments/"
                               "references.fasta"}


with open("code/datasets/public_illumina_arm_runs/samples.tsv", "w",
          newline="") as handle:
    out = csv.DictWriter(handle, COLUMNS, delimiter="\t",
                         lineterminator="\n")
    out.writeheader()
    source = hosts()
    out.writerows(row(r, source) for r in runs())
