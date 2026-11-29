"""Put the rows of each sample (run_samples.py) into the tables of the
evaluation, sorted:

- samples.tsv: one row per sample: the columns of the dataset that
  describe it (those of SAMPLE_COLUMNS it has), the file of reads flucut
  read (or "simulated"), the reads in it and the subtype flucut names;
- subtype_reads.tsv: one row per sample and gene (HA, NA): the second
  subtype expected (that of the minor strain where it differs from the
  major one, "none" where the sample has one subtype in the gene, empty
  for a sequenced sample), then what flucut reports
  (flucut_output.SUBTYPE_COLUMNS);
- read_agreement.tsv: one row per sample, segment and reference with
  votes: the reads with several voting probes, the reference, its
  subtype, its votes, the votes of the segment, the reads agreeing on it
  and those expected.

Usage:
  collect.py <dataset.yaml> <workdir> <results dir>
"""

import os
import re
import sys

import flucut_output
import simulated_samples
from studylib.dataset import Dataset, read_table

SAMPLE_COLUMNS = ["series", "subset", "run", "label", "subtype",
                  "genome", "minor_genome", "minor_share", "error_rate", "seed",
                  "reads_per_segment", "na_reads"]
LETTER = {"HA": "H", "NA": "N"}


def genome_subtypes(dataset):
  """The subtype of each genome of the `genomes` table, by name."""
  if not any(simulated_samples.is_simulated(r) for r in dataset.samples):
    return {}
  _, rows = read_table(dataset.get("resources.genomes"))
  return {r["genome"]: r["subtype"] for r in rows}


def gene_subtype(subtype, gene):
  """H<n> or N<n> of a subtype such as H5N1 ("" if it has none)."""
  m = re.search(LETTER[gene] + r"\d+", subtype.upper())
  return m.group(0) if m else ""


def expected_second(row, gene, subtypes):
  if not simulated_samples.is_simulated(row):
    return ""
  if not simulated_samples.has_minor(row):
    return "none"
  major = gene_subtype(subtypes[row["genome"]], gene)
  minor = gene_subtype(subtypes[row["minor_genome"]], gene)
  return "none" if major == minor else minor


def read_rows(path):
  with open(path) as f:
    return [line.rstrip("\n").split("\t") for line in f]


def write(path, header, rows):
  with open(path, "w") as f:
    f.write("\t".join(header) + "\n")
    for row in sorted(rows):
      f.write("\t".join(row) + "\n")


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  dataset = Dataset(sys.argv[1])
  workdir, results = sys.argv[2:]
  subtypes = genome_subtypes(dataset)
  described = [c for c in SAMPLE_COLUMNS if c in dataset.columns]
  samples, subtype_rows, agreement_rows = [], [], []
  missing = []
  for row in dataset.samples:
    out = os.path.join(workdir, row["sample"])
    if not os.path.exists(os.path.join(out, "subtypes.tsv")):
      missing.append(row["sample"])
      continue
    rows = read_rows(os.path.join(out, "subtypes.tsv"))
    with open(os.path.join(out, "reads_file.txt")) as f:
      reads_file = f.read().strip()
    samples.append([row["sample"]] + [row[c] for c in described] +
                   [reads_file, rows[0][0], rows[0][1]])
    for r in rows:
      gene = r[2]
      subtype_rows.append([row["sample"], gene,
                           expected_second(row, gene, subtypes)] + r[:2] +
                          r[3:])
    agreement_rows += [[row["sample"]] + r for r in
                       read_rows(os.path.join(out, "agreement.tsv"))]
  write(os.path.join(results, "samples.tsv"),
        ["sample"] + described + ["reads_file", "reads_in",
                                  "subtype_named"], samples)
  write(os.path.join(results, "subtype_reads.tsv"),
        ["sample", "gene", "expected_second", "reads_in", "subtype_named"]
        + flucut_output.SUBTYPE_COLUMNS, subtype_rows)
  write(os.path.join(results, "read_agreement.tsv"),
        ["sample", "segment", "reads", "reference", "subtype", "votes",
         "segment_votes", "agreeing", "expected"], agreement_rows)
  if missing:
    print("no output for %d samples: %s" % (len(missing),
                                            ", ".join(missing)),
          file=sys.stderr)


if __name__ == "__main__":
  main()
