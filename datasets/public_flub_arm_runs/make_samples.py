#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the three Nanopore runs of influenza B
of public_runs_non_h5n1 and the four Illumina runs of B/Victoria of
public_illumina_runs, with the places of their outputs (run from the root of
the data tree)."""

import csv

NANOPORE = "code/datasets/public_runs_non_h5n1/samples.tsv"
ILLUMINA = "code/datasets/public_illumina_runs/samples.tsv"
COLUMNS = ["sample", "project", "subtype", "group", "platform",
           "reads_source", "reads_1", "reads_2", "flucut_options",
           "irma_module", "flucut_dir", "irma_dir", "irma_untrimmed_dir",
           "consensus_dir", "references_path"]
# the project of each Illumina run (the sheet of the Illumina runs has none)
ILLUMINA_PROJECT = "PRJNA1426172"


def table(path: str) -> list[dict]:
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def row(sample: str, project: str, subtype: str, platform: str,
        reads: tuple) -> dict:
  return {
      "sample": sample, "project": project, "subtype": subtype,
      "group": f"{platform.capitalize()}-FluB", "platform": platform,
      "reads_source": "fastq", "reads_1": reads[0], "reads_2": reads[1],
      "flucut_options": "-p illumina" if platform == "illumina" else "",
      "irma_module": "FLU" if platform == "illumina" else "FLU-minion",
      "flucut_dir": f"processed/flucut-default/raw/public_runs/{sample}",
      "irma_dir": f"processed/IRMA/flucut-default/public_runs/{sample}",
      "irma_untrimmed_dir": f"processed/IRMA/raw/public_runs/{sample}",
      "consensus_dir": "analyses/consensus-tables/IRMA-flucut-default/"
                       f"public_runs/{sample}",
      # the references chosen from the reads (the classifier does not
      # handle influenza B)
      "references_path": "results/processing/sample-runner/raw/"
                         f"public_flub_arm_runs/{sample}/alignments/"
                         "references.fasta"}


def runs() -> list[dict]:
  out = [row(r["sample"], r["project"], r["subtype"], "nanopore",
             (r["reads_1"], ""))
         for r in table(NANOPORE) if r["subtype"].startswith("B")]
  out += [row(r["sample"], ILLUMINA_PROJECT, r["subtype"], "illumina",
              (r["reads_1"], r["reads_2"]))
          for r in table(ILLUMINA) if r["subtype"].startswith("B")]
  return out


with open("code/datasets/public_flub_arm_runs/samples.tsv", "w",
          newline="") as handle:
  out = csv.DictWriter(handle, COLUMNS, delimiter="\t",
                       lineterminator="\n")
  out.writeheader()
  out.writerows(runs())
