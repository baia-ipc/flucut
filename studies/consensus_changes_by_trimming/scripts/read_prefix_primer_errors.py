"""Do the reads that flucut puts at an internal site start with the primer?

For the reads that flucut (the arm given the isolate's records) classes
as internal at a reported site, and, as a control, the first reads by
name (setting control_reads) that flucut (the arm of the setting
trimmed_arm) classes as terminal, the left end of the amplicon (the
start of the read, or the end of a minus-strand read, turned round) is
searched for the better of the forms of the left primer in its first 40
bases (edit distance, whole primer). Written, per run and site: the
reads, the number of reads with 0, 1, 2, 3 and 4 or more errors, and the
median number of bases before the match; also the number of those reads
for which flucut names the left primer (`fl` tag; flucut's name of the
primer is the setting flucut_left_primer).

The sites are those of results/flucut_reported_sites.tsv for the arm
given the isolate's records (a read belongs to the site if its first
template base, the `ml` tag, is within the setting site_reads_within
bases of the site position).

Without such an arm the table is empty.

Usage: python3 read_prefix_primer_errors.py results/flucut_reported_sites.tsv
"""

import csv
import gzip
import statistics
import sys

import edlib

import trimmed_runs as tr
from Bio.Seq import reverse_complement

LEFT = 40


def raw_reads(run, names):
  """{name: sequence} of the untrimmed reads in names."""
  out = {}
  with gzip.open(tr.run_file(run, tr.UNTRIMMED, "fastq"), "rt") as f:
    for i, line in enumerate(f):
      if i % 4 == 0:
        name = line[1:].split()[0]
      elif i % 4 == 1 and name in names:
        out[name] = line.strip().upper()
  return out


def prefix_errors(seq, strand, prim):
  """(errors, bases before the match) of the primer at the amplicon's
  left end."""
  if strand == "-":
    seq = reverse_complement(seq)
  head = seq[:LEFT]
  best = None
  for p in prim.values():
    r = edlib.align(p, head, mode="HW", task="locations")
    if best is None or r["editDistance"] < best[0]:
      best = (r["editDistance"], r["locations"][0][0])
  return best


def summarise(label, run, record, site, names, strands, prim, tags):
  seqs = raw_reads(run, set(names))
  res = [prefix_errors(seqs[n], strands[n], prim) for n in names
         if n in seqs]
  hist = [sum(e == k for e, _ in res) for k in range(4)]
  hist.append(sum(e >= 4 for e, _ in res))
  before = statistics.median(b for _, b in res) if res else "NA"
  name = tr.setting("flucut_left_primer")
  uni12 = sum(tags[n].get("fl") == name for n in names)
  print("\t".join(map(str, [run, record, site, label, len(res), uni12] +
                          hist + [before])))


def main():
  print("\t".join(["run", "record", "site_position", "group", "reads",
                   "flucut_primer_uni12", "errors_0", "errors_1",
                   "errors_2", "errors_3",
                   "errors_4_or_more", "median_bases_before_primer"]))
  arm, control_arm = tr.isolate_arm(), tr.setting("trimmed_arm")
  if arm is None:
    return    # the reads' tags are not on the coordinates of the records
  within = tr.setting("site_reads_within")
  rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")
          if r["flucut"] == arm]
  sites = sorted({(r["run"], r["record"], int(r["site_reference_position"]))
                  for r in rows})
  tags_cache, controlled = {}, set()
  for run, record, site in sites:
    if run not in tags_cache:
      tags_cache[run] = (tr.flucut_tags(run, arm)[0],
                         tr.flucut_tags(run, control_arm)[0])
    iso, default = tags_cache[run]
    prim = tr.left_primer()
    inside = {n: t for n, t in iso.items()
              if t.get("ol") == "internal" and t["ml"][0] == record
              and abs(t["ml"][1] - site) <= within and "fs" in t}
    summarise("internal_site", run, record, site, list(inside),
              {n: t["fs"] for n, t in inside.items()}, prim, iso)
    if run in controlled:
      continue
    controlled.add(run)
    term = {n: t for n, t in default.items()
            if t.get("ol") == "terminal" and t.get("fs") in ("+", "-")}
    names = sorted(term)[:tr.setting("control_reads")]
    summarise("terminal_control", run, "all", "NA", names,
              {n: term[n]["fs"] for n in names}, prim, default)


if __name__ == "__main__":
  sys.exit(main())
