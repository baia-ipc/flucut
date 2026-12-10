#!/usr/bin/env python3
"""
The 3' priming sites of the mapping set on the coordinates of the IRMA
consensus without trimming, and the consensus changes of trimming that
lie at a site.

Each 3' site of listed_sites.tsv is on the coordinates of the reference
the classifier mapped the sample's reads to (the references.fasta of
the sample's classifier_dir); its position is carried to the consensus of the
sample's untrimmed IRMA run by aligning the two sequences. A consensus
change of the trimming pair overlaps a site when its position lies
between 15 bases before and 25 after the site (the footprint of the
primer, with a margin).

Usage:
    map_sites.py <samples.tsv> <listed_sites.tsv> <consensus_changes.tsv>
                 <out_dir>

Input: samples.tsv has the columns sample, irma_untrimmed_dir and
classifier_dir;
consensus_changes.tsv has the columns of the IRMA before/after
comparison (pair, pos_before, verdict, cause, reads_*).
Output (<out_dir>): sites_3p_mapped.tsv (the 3' sites with irma_pos),
consensus_changes_near_3p_sites.tsv (the changes at a site, with the
site) and overlap_summary.tsv (item, value: the counts).
"""

import argparse
import os

import pandas as pd
from Bio import SeqIO

from irma_coords import (classifier_references, find_irma_file,
                         ref_to_irma_map)
from site_places import (FAR_ITEM, FAR_LABEL, require_far_sites,
                         require_rows)

WINDOW = (-15, 25)       # the change's position minus the site's
# the haemagglutinin positions around the residue 351 primer site: on the
# reference, and on the consensus
I351_REF = (1040, 1090)
I351_IRMA = (1035, 1075)
MIN_END_READS = 10       # a change with this many reads ending at it
NEAR_UTR = 15            # a site off the aligned part: nearest base


def read_table(path: str) -> pd.DataFrame:
  return pd.read_csv(path, sep="\t", keep_default_na=False)


def site_irma_pos(cmap: dict, pos: int) -> int | None:
  """The consensus position of a site; for a site beyond the aligned
  part, the nearest aligned base before it, shifted."""
  if pos in cmap:
    return cmap[pos]
  for d in range(1, NEAR_UTR + 1):
    if (pos - d) in cmap:
      return cmap[pos - d] + d
  return None


def map_sites(sites: pd.DataFrame, irma_dirs: dict, classifier_dirs: dict):
  """The sites with their irma_pos; the number without an IRMA segment
  and without a position."""
  maps, refs = {}, {}
  rows = []
  no_segment = unmapped = 0
  for _, row in sites.iterrows():
    key = (row["sample_id"], row["reference"], row["gene"])
    if key not in maps:
      irma_dir = irma_dirs.get(key[0], "")
      fasta = find_irma_file(irma_dir, key[2], "fasta") if irma_dir else None
      if key[0] not in refs:
        refs[key[0]] = classifier_references(classifier_dirs[key[0]])
      if not fasta or key[1] not in refs[key[0]]:
        maps[key] = None
      else:
        rec = next(SeqIO.parse(fasta, "fasta"))
        maps[key] = ref_to_irma_map(refs[key[0]][key[1]], str(rec.seq).upper())
    if maps[key] is None:
      no_segment += 1
      irma_pos = None
    else:
      irma_pos = site_irma_pos(maps[key], int(row["position"]))
      unmapped += irma_pos is None
    rows.append({**row.to_dict(), "irma_pos": irma_pos})
  return pd.DataFrame(rows), no_segment, unmapped


def overlapping_changes(changes: pd.DataFrame, mapped: pd.DataFrame):
  """The changes within WINDOW of a mapped site of their sample and gene."""
  lo, hi = WINDOW
  out = []
  placed = mapped[mapped["irma_pos"].notna()]
  for sid, group in changes.groupby("sample_id"):
    sites = placed[placed["sample_id"] == sid]
    if sites.empty:
      continue
    for _, ch in group.iterrows():
      before = ch["pos_before_num"]
      if pd.isna(before):
        continue
      gene = "M" if ch["gene"] == "MP" else ch["gene"]
      for _, st in sites[sites["gene"] == gene].iterrows():
        ip = float(st["irma_pos"])
        dist = before - ip
        if lo <= dist <= hi:
          out.append({
            "sample_id": sid, "gene": ch["gene"],
            "pos_before": int(before), "pos_after": ch["pos_after"],
            "before": ch["before"], "after": ch["after"],
            "change": ch["change"], "depth_before": ch["depth_before"],
            "depth_after": ch["depth_after"], "verdict": ch["verdict"],
            "cause": ch["cause"], "reads_start": ch["reads_start"],
            "reads_end": ch["reads_end"],
            "reads_through": ch["reads_through"],
            "site_position": st["site_position"],
            "site_irma_pos": int(ip), "dist_from_site": int(dist),
            "site_place": st["place"],
            "site_reads_mapping": st["reads_mapping"],
            "site_reads_flucut": st["reads_flucut"],
          })
  return pd.DataFrame(out)


def summary(sites, mapped, no_segment, unmapped, changes, near) -> list:
  ha = mapped[mapped["gene"] == "HA"]
  ref_pos = ha["position"].astype(int)
  irma_pos = ha["irma_pos"].astype(float)
  far = near[(near["site_place"] == FAR_LABEL) &
             (pd.to_numeric(near["reads_end"], errors="coerce")
              >= MIN_END_READS)] if len(near) else near
  return [
    ("sites_3p", len(mapped)),
    ("sites_3p_with_consensus_position", int(mapped["irma_pos"].notna().sum())),
    ("sites_3p_without_irma_segment", no_segment),
    ("sites_3p_off_the_alignment", unmapped),
    ("changes_trimming", len(changes)),
    ("changes_at_a_3p_site", len(near)),
    (f"changes_at_a_site_{FAR_ITEM}_with_end_reads", len(far)),
    ("ha_sites_near_i351k_reference", int(ref_pos.between(*I351_REF).sum())),
    ("ha_sites_near_i351k_consensus",
     int((irma_pos.notna() & irma_pos.between(*I351_IRMA)).sum())),
  ]


def main(samples, sites_path, changes_path, out_dir) -> None:
  os.makedirs(out_dir, exist_ok=True)
  samples_df = read_table(samples)
  irma_dirs = dict(zip(samples_df["sample"], samples_df["irma_untrimmed_dir"]))
  classifier_dirs = dict(zip(samples_df["sample"],
                             samples_df["classifier_dir"]))
  sites = read_table(sites_path)
  sites = sites[sites["end"] == "3'"]
  require_rows(sites, "3' sites in the table of listed sites")
  require_far_sites(sites)
  changes = read_table(changes_path)
  changes = changes[changes["pair"] == "trimming"].copy()
  changes["pos_before_num"] = pd.to_numeric(changes["pos_before"],
                                            errors="coerce")
  mapped, no_segment, unmapped = map_sites(sites, irma_dirs, classifier_dirs)
  mapped.to_csv(os.path.join(out_dir, "sites_3p_mapped.tsv"), sep="\t",
                index=False)
  require_rows(mapped[mapped["irma_pos"].notna()],
               "3' site placed on a consensus",
               "no site of the table matches an IRMA segment of the samples")
  near = overlapping_changes(changes, mapped)
  require_rows(near, "consensus change within the window of a 3' site",
               "the join of the trimming changes and the sites is empty")
  near.to_csv(os.path.join(out_dir, "consensus_changes_near_3p_sites.tsv"),
              sep="\t", index=False)
  items = summary(sites, mapped, no_segment, unmapped, changes, near)
  pd.DataFrame(items, columns=["item", "value"]).to_csv(
    os.path.join(out_dir, "overlap_summary.tsv"), sep="\t", index=False)
  for item, value in items:
    print(f"{item}\t{value}")


if __name__ == "__main__":
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  for name in ("samples", "sites", "changes", "out_dir"):
    ap.add_argument(name)
  a = ap.parse_args()
  main(a.samples, a.sites, a.changes, a.out_dir)
