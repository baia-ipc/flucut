"""How many runs and positions change, by platform and influenza virus.

Reads results/consensus_differences.tsv and summary_by_position.tsv and
counts, for every group of runs (platform of the dataset's column
`platform`, and influenza A or B, from the names of the IRMA files) and for
all runs:

  runs                      runs of the group
  runs_with_change          runs with at least one changed position
  positions                 changed positions (substitutions, deletions
                            and insertions in the consensus of the
                            trimmed reads)
  substitutions, deletions, insertions   the same by type
  primer_base_positions     substitutions and deletions where the
                            untrimmed consensus carries the base of the
                            Uni12 primer aligned to the position and the
                            trimmed consensus does not
  flucut_site_positions     substitutions and deletions that lie under
                            the primer of an internal site flucut reports
                            (index 1 to the length of the primer)
  missense_changes          substitutions that change the amino acid of
                            their codon (the translated consensus of the
                            untrimmed and of the trimmed reads differ at
                            the residue, both a residue, no gap or stop)
  ha_residue_351_positions  changed positions in codon 351 of an HA
                            segment (numbered from its first codon)

Usage: python3 change_counts.py <results directory> > change_counts.tsv
"""

import csv
import os
import sys

import trimmed_runs as tr

AMINO = set("ACDEFGHIKLMNPQRSTVWY")
FIELDS = ["platform", "virus", "runs", "runs_with_change", "positions",
          "substitutions", "deletions", "insertions", "primer_base_positions",
          "flucut_site_positions", "missense_changes",
          "ha_residue_351_positions"]


def table(results, name):
  with open(os.path.join(results, f"{name}.tsv")) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def virus_of(run):
  """A or B, from the names of the IRMA files of the run"""
  folder = tr.run_file(run, tr.UNTRIMMED, "irma")
  return "B" if any(f.startswith("B_") for f in os.listdir(folder)) else "A"


def primer_base(row):
  return row["untrimmed_is_primer_base"] in ("yes", "both") and \
      row["trimmed_is_primer_base"] == "no"


def under_flucut_site(row, primer_length):
  index = row["flucut_primer_index"]
  return index not in ("", "NA") and 1 <= int(index) <= primer_length


def counts(group_runs, diffs, summary, primer_length):
  """one row of counts for the runs in group_runs"""
  runs = set(group_runs)
  d = [r for r in diffs if r["run"] in runs]
  s = [r for r in summary if r["run"] in runs]
  by_type = {t: sum(r["type"] == t for r in d) for t in ("sub", "del", "ins")}
  missense = [r for r in s if r["type"] == "sub"
              and r["aa_untrimmed"] in AMINO and r["aa_trimmed"] in AMINO
              and r["aa_untrimmed"] != r["aa_trimmed"]]
  return dict(
      runs=len(runs), runs_with_change=len({r["run"] for r in d}),
      positions=len(d), substitutions=by_type["sub"],
      deletions=by_type["del"], insertions=by_type["ins"],
      primer_base_positions=sum(primer_base(r) for r in s),
      flucut_site_positions=sum(under_flucut_site(r, primer_length)
                                for r in s),
      missense_changes=len(missense),
      ha_residue_351_positions=sum(
          r["segment"].startswith("HA") and r["residue"] == "351" for r in d))


def main(results):
  diffs = table(results, "consensus_differences")
  summary = table(results, "summary_by_position")
  primer_length = len(next(iter(tr.left_primer().values())))
  groups = {}
  for run in tr.runs():
    platform = tr.sample_value(run, "platform")
    groups.setdefault((platform, virus_of(run)), []).append(run)
  rows = [dict(platform=p, virus=v, **counts(r, diffs, summary,
                                             primer_length))
          for (p, v), r in sorted(groups.items())]
  rows.append(dict(platform="all", virus="A+B", **counts(
      tr.runs(), diffs, summary, primer_length)))
  print("\t".join(FIELDS))
  for row in rows:
    print("\t".join(str(row[f]) for f in FIELDS))


if __name__ == "__main__":
  main(sys.argv[1])
