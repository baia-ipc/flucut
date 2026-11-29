"""The internal priming sites found by the mapping (primer_starts.py) set
beside those flucut reports for the same sample.

flucut places a site at the first template base after the primer: for
a site of the left end, the mapping position plus the primer length; for
one of the right end, the mapping position minus it. A site of flucut
matches a mapping site of the same segment and end when that position is
within the range of positions flucut gives for its site (from, to),
widened by TOLERANCE bases; its reads are summed over the two read files
and over the sites which match.

Usage: python compare_sites.py <tables dir> <primers.yaml> <mapped dir>
Input: <tables dir>/primer_internal_sites.tsv, primer_site_bases.tsv,
flucut_internal_sites.tsv (studylib.flucut_tables); <mapped dir>/
<sample>.refs.fasta (the references of the sample).
Output: <tables dir>/internal_sites.tsv, one row per mapping site: the
reads that start there with a primer, the positions at which they carry
the primer's base where the spanning reads carry another (primer-derived
bases), the residues those bases would change in the main reading frame
of the segment (the longest open reading frame of the reference: the
residue number counted from its initiator methionine), and the reads
flucut reports at the matching site.
"""
import csv
import os
import sys

from primer_starts import read_primers
from studylib.orf import CODE, longest_orf

TOLERANCE = 3


def rows(path):
  return list(csv.DictReader(open(path), delimiter="\t"))


def read_refs(path):
  seqs, name = {}, None
  for line in open(path):
    if line.startswith(">"):
      name = line[1:].split()[0]
      seqs[name] = []
    else:
      seqs[name].append(line.strip().upper())
  return {k: "".join(v) for k, v in seqs.items()}


def residues(ref, derived):
  """The codons of the main reading frame of <ref> (the longest ORF)
    which hold primer-derived bases ({position: base}), as
    "<number><residue of ref>><residue with the primer's bases>"; those
    outside it as "UTR"."""
  start, end = longest_orf(ref)
  codons = {}
  for pos, base in derived.items():
    i = pos - 1
    if not start <= i < end:
      codons.setdefault("UTR", None)
      continue
    codons.setdefault((i - start) // 3, {})[i] = base
  out = []
  for n in sorted(k for k in codons if k != "UTR"):
    c = list(ref[start + 3 * n:start + 3 * n + 3])
    for i, base in codons[n].items():
      c[i - start - 3 * n] = base
    before = CODE.get(ref[start + 3 * n:start + 3 * n + 3], "X")
    after = CODE.get("".join(c), "X")
    out.append("%d%s>%s" % (n + 1, before, after))
  if "UTR" in codons:
    out.append("UTR")
  return ",".join(out)


def main(tables, primers_yaml, mapped_dir):
  length = {p["name"]: len(p["bases"]) for p in read_primers(primers_yaml)}
  flucut = rows(os.path.join(tables, "flucut_internal_sites.tsv"))
  bases = rows(os.path.join(tables, "primer_site_bases.tsv"))
  out = csv.writer(open(os.path.join(tables, "internal_sites.tsv"), "w"),
          delimiter="\t", lineterminator="\n")
  out.writerow(["run", "gene", "end", "position", "primer", "primer_reads",
         "reads_starting_here", "median_starts_around",
         "positions_primer_derived", "primer_derived_bases",
         "residues", "primer_derived_share", "flucut_position",
         "flucut_reads"])
  refs = {}
  for s in rows(os.path.join(tables, "primer_internal_sites.tsv")):
    n = length[s["primer"]]
    at = int(s["position"])
    expected = at + n if s["end"] == "left" else at - n
    derived = [b for b in bases
         if (b["run"], b["gene"], b["end"], b["site"]) ==
         (s["run"], s["gene"], s["end"], s["position"])
         and b["start_base"] == b["primer_base"]
         and b["start_base"] != b["spanning_base"]]
    near = [f for f in flucut
        if (f["run"], f["gene"], f["end"]) ==
        (s["run"], s["gene"], s["end"])
        and int(f["from"]) - TOLERANCE <= expected
        <= int(f["to"]) + TOLERANCE]
    if s["run"] not in refs:
      refs[s["run"]] = read_refs(os.path.join(mapped_dir,
                          s["run"] + ".refs.fasta"))
    effect = residues(refs[s["run"]][s["gene"]],
             {int(b["position"]): b["start_base"]
             for b in derived}) if derived else "none"
    # the share of the reads at a primer-derived position which carry
    # the primer's base: the starting reads which do, over them and
    # the spanning reads (the reads which start or end within a few
    # bases of the site are in neither)
    share = max((int(b["start_count"]) /
          (int(b["start_reads"]) + int(b["spanning_reads"]))
          for b in derived), default=None)
    out.writerow([s["run"], s["gene"], s["end"], s["position"],
           s["primer"], s["primer_reads"],
           s["reads_starting_here"], s["median_starts_around"],
           len(derived),
           ",".join("%s%s>%s" % (b["position"], b["spanning_base"],
                      b["start_base"]) for b in derived)
           or "none", effect,
           "%.4f" % share if share is not None else "NA",
           expected, sum(int(f["reads"]) for f in near)])


if __name__ == "__main__":
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(*sys.argv[1:])
