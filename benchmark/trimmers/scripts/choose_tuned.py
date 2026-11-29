"""Choose the parameters of each tuned configuration, for each kind of reads.

The tuning trims the reads of the tuning seed (one set per genome and
kind of reads) with every parameter set of the grid of a tool, and
scores them against the truth (read-simulation score-reads). The parameters chosen
for a kind are those with the fewest misplaced bases summed over the
genomes: template bases removed (from the reads written, and those of
the reads lost) plus primer, flank and internal-site bases kept, each
counted once. A tie goes to the fewer template bases removed, then to
the parameter set first in text order. A configuration restricted to
some values ("tuned:k=v|w" in configs.tsv) chooses among the sets with
these values.

Usage: choose_tuned.py <configs.tsv> <tuning scores.tsv>
Input: the tuning scores, with the columns kind, genome, family, params
and those of read-simulation score-reads.
Output: chosen.tsv on the standard output: config, kind, family,
params, misplaced bases, template removed, sets tried, and the
misplaced bases of the worst set tried.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import configs  # noqa: E402

MISPLACED = ("template_removed", "template_lost", "primer_kept",
             "flank_kept", "internal_kept")


def main():
  if len(sys.argv) != 3:
    sys.exit(__doc__)
  config_rows = configs.read_tsv(sys.argv[1])
  scores = configs.read_tsv(sys.argv[2])
  # misplaced and template bases of each (kind, family, params), summed
  # over the genomes
  totals = {}
  genomes = {}
  for r in scores:
    key = (r["kind"], r["family"], r["params"])
    t = totals.setdefault(key, [0, 0])
    t[0] += sum(int(r[c]) for c in MISPLACED)
    t[1] += int(r["template_removed"]) + int(r["template_lost"])
    genomes.setdefault(key, set()).add(r["genome"])
  n_genomes = max(len(g) for g in genomes.values())
  print("config\tkind\tfamily\tparams\tmisplaced\ttemplate_removed\t"
        "sets_tried\tmisplaced_worst")
  kinds = sorted({k for k, _, _ in totals})
  for c in config_rows:
    if not c["params"].startswith("tuned"):
      continue
    allowed = configs.restriction(c["params"])
    for kind in kinds:
      if not configs.runs_on(c, kind):
        continue
      candidates = [
          (t[0], t[1], params) for (k, f, params), t in totals.items()
          if k == kind and f == c["family"] and
          len(genomes[(k, f, params)]) == n_genomes and
          configs.matches(params, allowed)]
      if not candidates:
        sys.exit("no tuning scores of %s for %s reads" % (c["name"], kind))
      candidates.sort()
      best = candidates[0]
      print("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d" % (
          c["name"], kind, c["family"], best[2], best[0], best[1],
          len(candidates), max(x[0] for x in candidates)))


if __name__ == "__main__":
  main()
