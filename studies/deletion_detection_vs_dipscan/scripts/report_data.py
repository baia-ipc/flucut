"""The tables the report is built from: whatever subsets have been
compared and summarised."""

import os

import pandas as pd

from reads import fasta_lengths


def _read(path: str, **kwargs) -> pd.DataFrame:
  return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def load(samples_path: str, results: str, deletions_path: str,
         description: str = "") -> dict:
  """samples: the samples table; deletions: the simulated deletions
  with the length of their segment; datasets, by_share, by_deletion:
  {subset: table} of the subsets summarised; depths: the comparison of
  the simulated subsets, or None."""
  samples = _read(samples_path, dtype=str)
  deletions = pd.read_csv(deletions_path, sep="\t", comment="#",
                          dtype={"genome": str})
  reference_of = dict(zip(samples["genome"], samples["references"]))
  deletions["segment_length"] = [
    fasta_lengths(reference_of[g])[s] if g in reference_of else 0
    for g, s in zip(deletions["genome"], deletions["segment"])]
  sizes = samples["subset"].value_counts()
  data = {"samples": samples, "deletions": deletions, "datasets": {},
          "by_share": {}, "by_deletion": {}, "depths": None,
          "results": results, "description": description,
          "single": {n: int(sizes[n]) == 1 for n in sizes.index},
          "subset_of_figure": {
            f"{s}_{g}": s for s, g in zip(samples["subset"],
                                          samples["genome"])}}
  for subset in samples["subset"].unique():
    folder = os.path.join(results, "subsets", subset)
    path = os.path.join(folder, "all_samples.tsv")
    if not os.path.exists(path):
      continue
    table = _read(path, dtype={"genome": str})
    data["datasets"][subset] = table.merge(
      deletions[["genome", "subtype"]], on="genome")
    data["by_share"][subset] = _read(os.path.join(folder, "by_share.tsv"))
    data["by_deletion"][subset] = _read(
      os.path.join(folder, "by_deletion.tsv"), dtype={"genome": str})
  depths = os.path.join(results, "depths", "by_share.tsv")
  if len(simulated(data)) > 1 and os.path.exists(depths):
    data["depths"] = _read(depths)
  return data


def simulated(data: dict) -> dict[str, pd.DataFrame]:
  """The subsets with several samples per genome (the simulations)."""
  return {name: table for name, table in data["datasets"].items()
      if len(table) > 1}


def main_dataset(data: dict) -> dict[str, pd.DataFrame]:
  """The simulated dataset the figures show: the one with most reads
    per sample among those compared completely, else the one with most
    samples compared. The others are compared to it in one section."""
  sims = simulated(data)
  if not sims:
    return {}
  wanted = data["samples"]["subset"].value_counts()
  complete = [n for n, t in sims.items() if len(t) == wanted[n]]
  if complete:
    name = max(complete, key=lambda n: sims[n]["read_pairs"].median())
  else:
    name = max(sims, key=lambda n: len(sims[n]))
  return {name: sims[name]}


def number(column: pd.Series) -> pd.Series:
  return pd.to_numeric(column, errors="coerce")


def genome_order(table: pd.DataFrame) -> pd.DataFrame:
  """One row per genome, by deletion length, with a label."""
  genomes = (table.drop_duplicates("genome")
       .sort_values("deletion_length").copy())
  genomes["label"] = [
    f"{g} {s.split('_')[-1]} {p} ({n} nt)" for g, s, p, n in zip(
      genomes["genome"], genomes["segment"],
      genomes["simulated_deletion"], genomes["deletion_length"])]
  return genomes
