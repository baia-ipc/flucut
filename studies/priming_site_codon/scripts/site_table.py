"""One row per sample: the codon shares at the priming site in the
untrimmed reads, the primed reads left after trimming, the read starts
at the site against the median window, and the consensus codon before
trimming, after trimming and after removing only the internal primers.

The labels of each row are the dataset columns named in the setting
`labels` ("-" where the dataset has no such column or the value is
empty); `subtype` among them is IRMA's call (irma_subtype.tsv).

Usage: site_table.py <site_reads.tsv> <consensus_codon.tsv>
                     <irma_subtype.tsv> > site_codon_by_run.tsv
"""

import collections
import sys

import site_lib

MEASURES = ["primed_reads", "primed_primer_codon", "primed_pct",
            "fragment_start_reads", "primed_unreached_reads",
            "primed_mixed_reads", "spanning_reads",
            "spanning_template_codon", "spanning_pct",
            "primed_reads_trimmed", "site_window_starts",
            "median_window_starts", "start_enrichment",
            "consensus_untrimmed", "consensus_trimmed",
            "consensus_internal_primers_only", "default_effect",
            "internal_primers_effect"]


def counts_by_sample(path):
  """{(sample, read_set): {class: Counter(codon -> reads)}}"""
  out = collections.defaultdict(
      lambda: collections.defaultdict(collections.Counter))
  for r in site_lib.read_tsv(path):
    out[(r["sample"], r["read_set"])][r["class"]][r["codon"]] += \
        int(r["reads"])
  return out


def share(counter, codon):
  """reads counted, reads carrying <codon>, and the share in percent"""
  total = sum(counter.values())
  n = counter.get(codon, 0)
  return total, n, f"{100.0 * n / total:.1f}" if total else "-"


IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
         "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def primer_or_mixture(codon, primer, template):
  """the primer's codon, or a codon whose bases are each one of the
  bases the primer's or the template's codon has there"""
  return len(codon) == 3 and all(
      set(IUPAC.get(c, "")) & {p, t}
      for c, p, t in zip(codon, primer, template)) and codon != template


def effect(before, after, primer, template):
  """What a run of flucut makes of the consensus codon: `fixed` (the
  primer's codon, or a mixture of it and the template's, becomes the
  template's), `no call` (the codon is no longer read, or has an N),
  `unchanged`, `no codon` (read in neither), or `changed otherwise`"""
  read = [c not in (None, "", "-") for c in (before, after)]
  if not any(read):
    return "no codon"
  if before == after:
    return "unchanged"
  if not read[1] or "N" in after:
    return "no call"
  if read[0] and after == template and primer_or_mixture(
      before, primer, template):
    return "fixed"
  return "changed otherwise"


def measures(untrimmed, trimmed, before, after, arm, primer, template):
  """the columns of MEASURES: the read counts, and the consensus codon
  with the effect on it of the default run (`after`) and of the run that
  only removes the internal primers (`arm`)"""
  bg = untrimmed["background"]
  at_site, median = bg.get("site_window", 0), bg.get("median_window", 0)
  return [*share(untrimmed["primed"], primer),
          sum(untrimmed["fragment_start"].values()),
          sum(untrimmed["primed_unreached"].values()),
          sum(untrimmed["primed_mixed"].values()),
          *share(untrimmed["spanning"], template),
          sum(trimmed["primed"].values()),
          at_site, median, f"{at_site / median:.1f}" if median else "-",
          before or "-", after or "-", arm or "-",
          effect(before, after, primer, template),
          effect(before, arm, primer, template)]


def main():
  site = site_lib.priming_site()
  counts = counts_by_sample(sys.argv[1])
  codon = {(r["sample"], r["assembly"]): r["codon"]
           for r in site_lib.read_tsv(sys.argv[2])}
  subtype = {r["sample"]: r["subtype"]
             for r in site_lib.read_tsv(sys.argv[3])}
  labels = list(site_lib.setting("labels"))
  rows = []
  for s in site_lib.dataset().samples:
    name = s["sample"]
    values = dict(s, subtype=subtype.get(name, "-"))
    rows.append(
        [name] + [values.get(c) or "-" for c in labels]
        + measures(counts[(name, "untrimmed")], counts[(name, "trimmed")],
                   codon.get((name, "untrimmed")),
                   codon.get((name, "trimmed")),
                   codon.get((name, "internal-primers-only")),
                   site.primer_codon, site.template_codon))
  site_lib.write_tsv(sys.stdout, ["sample"] + labels + MEASURES, rows)


if __name__ == "__main__":
  main()
