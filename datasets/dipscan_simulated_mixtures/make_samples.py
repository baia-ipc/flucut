#!/usr/bin/env python3
"""Write samples.tsv: the test sample shipped with DIPScan and the
simulated samples of the two unpacked Zenodo archives.

Usage (from this directory):
  make_samples.py > samples.tsv

A sample is named <subset>_<label>; its label is its name in the archive
(<genome>_<full>-<deleted>, the percentages of reads from the full-length
genome and from the genome with the deletion) and in DIPScan's run of its
subset. Paths are relative to this directory.
"""

import glob
import os
import re

ANALYSIS = ("publication/dipscan_analysis/"
            "pasteur-cnrvir-dipscan_analysis-97bdf63")
TEST_DATA = "../../tools/dipscan/dipscan/test_data"
# DIPScan's outputs of the samples: one run per subset
DIPSCAN_RUNS = ("../../results/studies/deletion_detection_vs_dipscan/"
                "dipscan_simulated_mixtures/dipscan")
SUBSETS = {"simulated_1pc": "reads/Simulated_Data_1pc",
           "simulated_10pc": "reads/Simulated_Data_10pc"}
REFERENCES = {"H1N1": "H1N1", "H3N2": "H3N2", "B/Victoria": "VIC"}
COLUMNS = ["sample", "subset", "label", "genome", "subtype",
           "delvg_read_share", "reads_1", "reads_2", "reference_path",
           "consensus_path", "dipscan_dir", "flucut_options"]


def subtypes():
  rows = [line.rstrip("\n").split("\t") for line in open("deletions.tsv")
          if not line.startswith("#")]
  return {r[0]: r[1] for r in rows[1:]}


def row(subset, label, genome, subtype, share, reads_1, reads_2, reference,
        consensus=""):
  return [f"{subset}_{label}", subset, label, genome, subtype, share,
          reads_1, reads_2, reference, consensus,
          f"{DIPSCAN_RUNS}/{subset}", "-p illumina"]


def main():
  subtype = subtypes()
  rows = [row("bundled", "202503268", "202503268", subtype["202503268"],
              "0.30", f"{TEST_DATA}/202503268_70-30_ss_R1.fastq.gz",
              f"{TEST_DATA}/202503268_70-30_ss_R2.fastq.gz",
              f"{TEST_DATA}/H3N2_full_genome.fasta",
              f"{TEST_DATA}/202503268_consensus.fasta")]
  for subset, folder in SUBSETS.items():
    for reads_1 in sorted(glob.glob(f"{folder}/*_R1.fastq.gz")):
      label = os.path.basename(reads_1).removesuffix("_R1.fastq.gz")
      genome, _, deleted = re.fullmatch(r"(\d+)_(\d+)-(\d+)", label).groups()
      reference = (f"{ANALYSIS}/references/"
                   f"{REFERENCES[subtype[genome]]}_full_genome.fasta")
      rows.append(row(subset, label, genome, subtype[genome],
                      f"{int(deleted) / 100:.2f}", reads_1,
                      reads_1.replace("_R1.fastq.gz", "_R2.fastq.gz"),
                      reference))
  print(*COLUMNS, sep="\t")
  for r in sorted(rows):
    print(*r, sep="\t")


if __name__ == "__main__":
  main()
