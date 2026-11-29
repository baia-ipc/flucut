#!/usr/bin/env python3
"""What flucut read against the haemagglutinin deposited for the same
sample.

For every sample whose dataset row names a deposited haemagglutinin
(deposited_ha_path), the cleavage site is read out of that record the way
flucut reads it out of a read: find the fusion peptide, take the residues
in front of it. The record is what another laboratory published for the
same virus, and for a public run it is the only reference point that does
not come from this project.

The comparison is one-sided on purpose. flucut's verdict is about the
reads; the deposited record is an assembly made by someone else with
tools we did not see. Where the two agree, the reading is supported from
outside; where they differ, the table says so and nothing more, because
neither is established as the truth.

Two things are reported per sample and must not be confused: the reading
- monobasic or multibasic, which is what the pathotype turns on and what
the verdict is about - and the residues printed, which are the last eight
in front of HA2 and can cut the front off a longer basic run without
changing the reading.

Usage:
    deposited_sites.py <results dir>
"""

import os
import sys

import peptide
import run_files
from studylib.sequences import one_sequence
from studylib.tables import read_tsv, write_tsv

# columns of the dataset that say what the deposited record is
CARRIED = ["ha_accession", "strain", "project", "platform", "protocol",
           "subtype", "pathotype", "pathotype_source"]


def main() -> None:
  results = sys.argv[1]
  ds = run_files.dataset()
  sites = {r["sample"]: r
           for r in read_tsv(os.path.join(results, run_files.SITES))}
  has_pathotype = "pathotype" in ds.columns

  rows = []
  for sample in ds.samples:
    name = sample["sample"]
    path = sample.get("deposited_ha_path", "")
    if not path:
      continue
    if not os.path.exists(path):
      print(f"{name}: no deposited record at {path}")
      continue
    seq = one_sequence(path)
    deposited = peptide.site_of(seq)
    before = deposited["before"]
    site = before[-peptide.SITE_AA:] if before else ""
    # the residue just in front of the window flucut prints: a basic one
    # there means the run reaches further back than what is printed
    just_before = (before[-peptide.SITE_AA - 1]
                   if len(before) > peptide.SITE_AA else "")
    found = sites.get(name, {})
    read = found.get("fc_protein", "")
    row = {"sample": name}
    row.update({c: sample.get(c, "")
                for c in CARRIED if c in ds.columns})
    row.update({
        "ha_length": len(seq),
        "deposited_site": site,
        "deposited_in_front_of_ha2": before,
        "deposited_fusion_peptide": deposited["peptide"],
        "fusion_peptide_intact": deposited["intact"],
        "why_no_deposited_site": deposited["why"],
        "basic_in_the_site": peptide.basic(site),
        "basic_in_the_last_12": peptide.basic(before[-12:]),
        "residue_in_front_of_the_site": just_before,
        "window_cuts_the_basic_run": just_before in ("R", "K"),
        "flucut_site": read,
        "flucut_fusion_peptide": found.get("fc_fusion_peptide", ""),
        "flucut_reads": found.get("fc_reads", ""),
        "flucut_support": found.get("fc_support", ""),
        "flucut_control_support": found.get("fc_control_support", ""),
        "flucut_reads_as": found.get("fc_reads_as", ""),
        "flucut_verdict": found.get("fc_verdict", ""),
        "same_residues": bool(site and read and site == read),
        "same_reading": bool(site and read
                             and peptide.is_multibasic(site)
                             == peptide.is_multibasic(read)),
    })
    if has_pathotype:
      pathotype = sample.get("pathotype", "")
      row["reading_matches_pathotype"] = (
          "" if not read or not pathotype else
          "yes" if ((found.get("fc_reads_as") == "multibasic")
                    == (pathotype.upper() == "HPAI")) else "no")
    rows.append(row)

  if not rows:
    print("no sample names a deposited haemagglutinin")
    return
  rows.sort(key=lambda r: r["sample"])
  write_tsv(os.path.join(results, "deposited_comparison.tsv"), rows)

  same = sum(1 for r in rows if r["same_residues"])
  reading = sum(1 for r in rows if r["same_reading"])
  firm = sum(1 for r in rows if r["flucut_verdict"] == "firm")
  intact = sum(1 for r in rows if r["fusion_peptide_intact"])
  cuts = sum(1 for r in rows if r["window_cuts_the_basic_run"])
  print(f"{len(rows)} samples with a deposited haemagglutinin: {same} "
        f"where flucut's residues equal the deposited ones, {reading} "
        f"where the reading agrees, {firm} called firm; the deposited "
        f"fusion peptide is intact in {intact}, and in {cuts} a basic "
        f"residue stands just in front of the residues printed")


if __name__ == "__main__":
  main()
