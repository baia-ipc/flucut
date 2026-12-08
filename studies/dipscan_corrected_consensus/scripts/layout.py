"""Where the files of a run are, the arms, and the mixture bands.

The output directory (the environment variable OUT, set by run.sh) holds:

  work/samples.tsv            the samples (run.sh)
  work/irma_before/<sample>/  IRMA on the raw reads
  work/flucut/<sample>/       flucut's reads by class
  work/irma_after/<sample>/   IRMA on the reads without the deletion class
  work/dipscan/               DIPScan's output for all samples
  work/failures/<step>/<sample>.txt   why a step failed on a sample
  results/consensus/<arm>/<sample>.fasta   the consensus of each arm,
                              one record per segment (see fasta_io.py)
  results/tables/             the tables
"""

import csv
import os

# the arms, in the order of the tables, with what each is
ARMS = {
    "irma_before": "IRMA on the raw reads",
    "dipscan": "DIPScan correction of the IRMA consensus of the raw reads",
    "irma_after": "IRMA on the reads of flucut without the deletion class",
}


def out_dir():
  return os.environ["OUT"]


def tables_dir():
  return f"{out_dir()}/results/tables"


def consensus_path(arm, sample):
  return f"{out_dir()}/results/consensus/{arm}/{sample}.fasta"


def samples():
  """The rows of work/samples.tsv, as dicts."""
  with open(f"{out_dir()}/work/samples.tsv") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def band(mixture):
  """The mixture band: share of the reads from the deletion genome."""
  m = int(mixture)
  return "0%" if m == 0 else "10-40%" if m < 50 else "50-90%"
