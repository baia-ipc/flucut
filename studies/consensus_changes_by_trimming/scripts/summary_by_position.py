"""One row per examined position, from the other tables of the results
directory.

Joins consensus_differences, protein_differences, read_groups,
flucut_reported_sites (the arm given the isolate's records),
flucut_site_reads (both strands), site_primer_similarity and
other_isolates. With W the windows of the setting windows, and M the
first of them (the main window), the columns are:

  consensus         untrimmed and trimmed base, residue change
  reads_*           reads covering the position, by where their Uni12
                    end (left end of the alignment) lies: start = at most
                    W bases upstream of the position or at it, through =
                    further upstream; the share of start reads, and the
                    bases (A,C,G,T,deletion) of each group for W = M
  untrimmed_base_share  share of all covering reads with the base of the
                    untrimmed consensus
  start_has_untrimmed_base_WM, through_has_trimmed_base_WM
                    share of the start reads with the base of the
                    untrimmed consensus, of the through reads with the
                    base of the trimmed consensus (substitutions only)
  flucut_*          the site flucut reports (position of the first
                    template base, range, reads) and the number of reads
                    it classes as primed there, with the bases they carry
  primer_*          errors of the best Uni12 match in the untrimmed and the
                    trimmed consensus, index of the position in the primer

Usage: python3 summary_by_position.py <results directory>
  (reads its tables, writes the summary to standard output)
"""

import csv
import os
import sys

import trimmed_runs as tr


def table(results, name):
  with open(os.path.join(results, f"{name}.tsv")) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def key(r):
  return (r["run"], r["segment"], int(r["position"]))


def share(n, total, digits):
  """n / total rounded, NA when there is nothing to divide by."""
  return round(n / total, digits) if total else "NA"


def main():
  results = sys.argv[1]
  windows = list(tr.setting("windows"))
  m = windows[0]

  def tab(name):
    return table(results, name)

  diffs = [r for r in tab("consensus_differences") if r["type"] != "ins"]
  groups = {}
  for r in tab("read_groups"):
    if r["strands"] == "both":
      groups[key(r) + (int(r["window"]),)] = r
  sites = {key(r): r for r in tab("flucut_reported_sites")
           if r["flucut"] == tr.isolate_arm()}
  primed = {key(r): r for r in tab("flucut_site_reads")
            if r["strands"] == "both" and r["class"] == "internal_covering"}
  sim = {key(r): r for r in tab("site_primer_similarity")}
  aa = {(r["run"], r["segment"], r["residue"]): r
        for r in tab("protein_differences")}
  other = {key(r): r for r in tab("other_isolates")}
  cols = ["run", "segment", "record", "position", "type", "residue",
          "untrimmed_base", "trimmed_base", "aa_untrimmed", "aa_trimmed",
          "reads_covering", "untrimmed_base_share"]
  for w in windows:
    cols += [f"start_W{w}", f"through_W{w}", f"start_share_W{w}"]
  cols += [f"start_W{m}_{b}" for b in "ACGTD"]
  cols += [f"through_W{m}_{b}" for b in "ACGTD"]
  cols += [f"start_has_untrimmed_base_W{m}", f"through_has_trimmed_base_W{m}"]
  cols += ["flucut_site_position", "flucut_site_from", "flucut_site_to",
           "flucut_site_reads", "flucut_primer_index", "flucut_primed_reads"]
  cols += [f"flucut_primed_{b}" for b in "ACGTD"]
  cols += ["primer_errors_untrimmed", "primer_errors_trimmed",
           "untrimmed_is_primer_base", "trimmed_is_primer_base",
           "other_isolates_equal_trimmed", "complete_reference_equal_trimmed"]
  print("\t".join(cols))
  for d in diffs:
    k = key(d)
    out = {c: d.get(c, "NA") for c in cols}
    g = {w: groups[k + (w,)] for w in windows}
    # start and through together are all the reads covering the position,
    # whatever the window
    total = int(g[m]["n_start"]) + int(g[m]["n_through"])
    a = aa.get((d["run"], d["segment"], d["residue"]))
    if a:
      out["aa_untrimmed"], out["aa_trimmed"] = a["aa_untrimmed"], \
          a["aa_trimmed"]
    elif d["residue"] != "NA":
      out["aa_untrimmed"] = out["aa_trimmed"] = "silent"
    colname = {"A": "A", "C": "C", "G": "G", "T": "T"}.get(
        d["untrimmed_base"])
    if colname:
      n = sum(int(g[m][f"{grp}_{colname}"]) for grp in ("start", "through"))
    out["reads_covering"] = total
    out["untrimmed_base_share"] = share(n, total, 3) if colname else "NA"
    for w in windows:
      out[f"start_W{w}"] = g[w]["n_start"]
      out[f"through_W{w}"] = g[w]["n_through"]
      out[f"start_share_W{w}"] = g[w]["share_start"]
    for b in "ACGTD":
      out[f"start_W{m}_{b}"] = g[m][f"start_{b}"]
      out[f"through_W{m}_{b}"] = g[m][f"through_{b}"]
    if d["type"] == "sub":
      st, th = int(g[m]["n_start"]), int(g[m]["n_through"])
      out[f"start_has_untrimmed_base_W{m}"] = share(
          int(g[m][f"start_{d['untrimmed_base']}"]), st, 4)
      out[f"through_has_trimmed_base_W{m}"] = share(
          int(g[m][f"through_{d['trimmed_base']}"]), th, 4)
    s = sites.get(k)
    if s:
      out.update(flucut_site_position=s["site_reference_position"],
                 flucut_site_from=s["site_from"], flucut_site_to=s["site_to"],
                 flucut_site_reads=s["site_reads"],
                 flucut_primer_index=s["primer_index"])
    p = primed.get(k)
    if p:
      out["flucut_primed_reads"] = p["reads"]
      for b in "ACGTD":
        out[f"flucut_primed_{b}"] = p[f"n_{b}"]
    sm = sim.get(k)
    if sm:
      out.update(primer_errors_untrimmed=sm["errors_untrimmed"],
                 primer_errors_trimmed=sm["errors_trimmed"],
                 untrimmed_is_primer_base=sm["untrimmed_is_primer"],
                 trimmed_is_primer_base=sm["trimmed_is_primer"])
    o = other.get(k)
    if o:
      out["other_isolates_equal_trimmed"] = o["isolates_equal_trimmed"]
      out["complete_reference_equal_trimmed"] = o["reference_equal_trimmed"]
    print("\t".join(str(out[c]) for c in cols))


if __name__ == "__main__":
  main()
