"""The rows of site_codon_by_run.tsv grouped by each column of the
setting `group_by`: per group, the runs, the pooled primed reads and
those with the primer's codon, the pooled spanning reads and those with
the template's codon, and how the consensus codon moved on trimming:
from the primer's codon to the template's, unchanged, another change,
or missing (no codon read in one of the two assemblies).

Usage: site_summary.py <site_codon_by_run.tsv> > site_codon_summary.tsv
"""

import collections
import sys

import site_lib

COLUMNS = ["grouping", "group", "runs", "primed_reads",
           "primed_primer_codon", "primed_pct", "spanning_reads",
           "spanning_template_codon", "spanning_pct",
           "consensus_primer_to_template", "consensus_unchanged",
           "consensus_other_change", "consensus_missing"]


def num(v):
  try:
    return int(v)
  except ValueError:
    return 0


def pct(n, total):
  return f"{100.0 * n / total:.1f}" if total else "-"


def consensus_moves(rows, primer, template):
  """[primer to template, unchanged, other change, missing]"""
  moves = [0, 0, 0, 0]
  for r in rows:
    b, a = r["consensus_untrimmed"], r["consensus_trimmed"]
    if b in ("-", "") or a in ("-", ""):
      moves[3] += 1
    elif b == primer and a == template:
      moves[0] += 1
    elif b == a:
      moves[1] += 1
    else:
      moves[2] += 1
  return moves


def group_row(grouping, name, rs, primer, template):
  pt = sum(num(r["primed_reads"]) for r in rs)
  pn = sum(num(r["primed_primer_codon"]) for r in rs)
  st = sum(num(r["spanning_reads"]) for r in rs)
  sn = sum(num(r["spanning_template_codon"]) for r in rs)
  return [grouping, name, len(rs), pt, pn, pct(pn, pt), st, sn,
          pct(sn, st), *consensus_moves(rs, primer, template)]


def main():
  site = site_lib.priming_site()
  rows = site_lib.read_tsv(sys.argv[1])
  print("\t".join(COLUMNS))
  for grouping in site_lib.setting("group_by"):
    groups = collections.defaultdict(list)
    for r in rows:
      groups[r.get(grouping) or "-"].append(r)
    for name, rs in sorted(groups.items()):
      row = group_row(grouping, name, rs, site.primer_codon,
                      site.template_codon)
      print("\t".join(str(v) for v in row))


if __name__ == "__main__":
  main()
