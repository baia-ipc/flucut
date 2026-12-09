# (c) 2026 Giorgio Gonnella
"""Call the clade of the haemagglutinin of each built-in reference with
Nextclade.

flucut itself calls no clade; this table only describes the references.
Nextclade has a dataset for H5Nx (all clades), for H1N1pdm09, for H3N2
and for B/Victoria; the HA records of other subtypes, and the records
of the other segments, have no clade. A call whose overall QC status is
"bad" (the record is too far from the dataset), and a record that
Nextclade leaves unassigned, have an empty clade.

Output (tab-separated, one row per HA record):

  accession, dataset, clade, qc_status

dataset is the directory of --datasets used; clade is empty when the
record has no dataset or the QC status is bad.

Usage:

  python3 scripts/reference_clades.py reference_records.tsv \\
      references.fasta [more.fasta ...] clades.tsv \\
      --datasets tools/nextclade_datasets --nextclade nextclade
"""

import argparse
import csv
import os
import re
import subprocess
import tempfile

# dataset directory (prefix) for each kind of HA record
DATASETS = {"h5": "iav-h5-ha-all-clades", "h1n1pdm": "flu-h1n1pdm-ha",
            "h3n2": "flu-h3n2-ha", "vic": "flu-vic-ha"}


def dataset_key(record):
  """The key of DATASETS for an HA record, or None."""
  if record["virus"] == "B":
    return "vic" if record["lineage"] in ("Victoria", "") else None
  subtype = record["subtype"]
  if re.match(r"H5N\d+$", subtype):
    return "h5"
  return {"H1N1": "h1n1pdm", "H3N2": "h3n2"}.get(subtype)


def read_fasta(paths):
  seqs, name = {}, None
  for path in paths:
    with open(path) as f:
      for line in f:
        if line.startswith(">"):
          name = line[1:].split()[0]
          seqs[name] = []
        elif name:
          seqs[name].append(line.strip())
  return {k: "".join(v) for k, v in seqs.items()}


def find_dataset(root, prefix):
  found = sorted(d for d in os.listdir(root) if d.startswith(prefix + "_"))
  if not found:
    raise SystemExit(f"no dataset {prefix}_* in {root}")
  return os.path.join(root, found[-1])


def run_nextclade(nextclade, dataset, seqs, workdir):
  fasta = os.path.join(workdir, "in.fasta")
  out = os.path.join(workdir, "out.tsv")
  with open(fasta, "w") as f:
    for name, seq in seqs.items():
      f.write(f">{name}\n{seq}\n")
  subprocess.run([nextclade, "run", "--input-dataset", dataset,
                  "--output-tsv", out, fasta], check=True,
                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
  with open(out) as f:
    return {r["seqName"]: r for r in csv.DictReader(f, delimiter="\t")}


def main():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  p.add_argument("records")
  p.add_argument("files", nargs="+",
                 help="FASTA files of the references, then the output")
  p.add_argument("--datasets", default="tools/nextclade_datasets")
  p.add_argument("--nextclade", default="nextclade")
  a = p.parse_args()
  fasta_paths, out_path = a.files[:-1], a.files[-1]
  seqs = read_fasta(fasta_paths)
  with open(a.records) as f:
    ha = [r for r in csv.DictReader(f, delimiter="\t")
          if (r["segment"] or ("4" if r["group"].startswith("HA-") else ""))
          == "4"]
  rows = {}
  with tempfile.TemporaryDirectory() as work:
    for key, prefix in DATASETS.items():
      mine = {r["accession"]: seqs[r["accession"]]
              for r in ha if dataset_key(r) == key}
      if not mine:
        continue
      result = run_nextclade(a.nextclade, find_dataset(a.datasets, prefix),
                             mine, work)
      for acc in mine:
        res = result.get(acc, {})
        qc = res.get("qc.overallStatus", "")
        clade = res.get("clade", "")
        if qc == "bad" or clade == "unassigned":
          clade = ""
        rows[acc] = (prefix, clade, qc)
  with open(out_path, "w") as f:
    f.write("accession\tdataset\tclade\tqc_status\n")
    for r in ha:
      acc = r["accession"]
      prefix, clade, qc = rows.get(acc, ("", "", ""))
      f.write(f"{acc}\t{prefix}\t{clade}\t{qc}\n")
  print(f"{out_path}: {len(ha)} HA records, "
        f"{sum(1 for v in rows.values() if v[1])} with a clade")


if __name__ == "__main__":
  main()
