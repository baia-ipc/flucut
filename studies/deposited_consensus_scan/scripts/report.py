#!/usr/bin/env python3
"""Write report.md from the tables of a run: numbers, tables and the
conditions computed from them, no interpretation.

Usage: report.py <config> <output-dir>
"""
import collections
import csv
import os
import re
import subprocess
import sys


def config(path):
    out = subprocess.run(["bash", "-c", "source '%s'; for v in NAME QUERY MOTIF "
        "VARIANT WILDTYPE CONTROL PLATFORM SITE_OFFSET WINDOW; do echo \"$v=${!v}\"; "
        "done" % path], capture_output=True, text=True).stdout
    return dict(l.split("=", 1) for l in out.splitlines())


def table(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path), delimiter="\t", quoting=csv.QUOTE_NONE))


def md(rows, cols, heads=None):
    heads = heads or cols
    lines = ["| " + " | ".join(heads) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(r[c]) for c in cols) + " |" for r in rows]
    return "\n".join(lines) + "\n"


def pct(n, d):
    return "%d (%.0f %%)" % (n, 100.0 * n / d) if d else "0"


def main():
    cfg, out = config(sys.argv[1]), sys.argv[2]
    T = lambda n: table(os.path.join(out, n))
    q = (T("query.tsv") or [{}])[0]
    plat = cfg["PLATFORM"]
    tech_re = {"ILLUMINA": "illumina", "OXFORD_NANOPORE": "nanopore"}.get(plat, "")
    L = []
    w = L.append
    w("# %s\n" % cfg["NAME"])
    w("Counts are a property of the database on the date of the query, not of "
      "the tool. Running again later gives other numbers.\n")
    w("## Query\n")
    w("- query: `%s`\n- run on: %s\n- records found: %s, fetched: %s" %
      (q.get("query"), q.get("date"), q.get("found"), q.get("fetched")))
    w("- motif: `%s`, residue reported: capture group; variant %s, wild type %s"
      % (cfg["MOTIF"], cfg["VARIANT"], cfg["WILDTYPE"]))
    w("- platform restriction: %s\n" % (plat or "none"))

    w("## Screen\n")
    tally = T("tally.tsv")
    w(md(tally, ["residue", "records"]))
    screen = {r["accession"]: r for r in T("screen.tsv")}
    ctl = screen.get(cfg["CONTROL"], {}).get("residue")
    w("Positive control %s: residue %s (%s)\n" %
      (cfg["CONTROL"], ctl, "positive" if ctl == cfg["VARIANT"] else "NOT positive"))

    links = T("links.tsv")
    rr = {r["accession"]: r for r in T("record_runs.tsv")}
    runs = T("runs.tsv")
    if tech_re:
        links = [r for r in links if re.search(tech_re, r["technology"], re.I)]
        runs = [r for r in runs if r["platform"] == plat]
    n = len(links)
    w("## Records carrying the variant\n")
    w("%d records%s.\n" % (n, " reporting %s sequencing" % plat if plat else ""))
    tech = collections.Counter(r["technology"] for r in links)
    w(md([{"t": t, "n": c} for t, c in tech.most_common()],
         ["t", "n"], ["sequencing technology (record comment)", "records"]))

    def n_with(f):
        return sum(1 for r in links if f(r))
    pr = lambda r: int(rr.get(r["accession"], {}).get("project_runs", 0) or 0)
    sr = lambda r: int(rr.get(r["accession"], {}).get("sample_runs", 0) or 0)
    nm = lambda r: rr.get(r["accession"], {}).get("name_matched_runs", "-") != "-"
    el = lambda r: int(r["entrez_sra_links"]) > 0
    paths = [
        ("names a BioProject", n_with(lambda r: r["bioproject"] != "-")),
        ("names a BioSample", n_with(lambda r: r["biosample"] != "-")),
        ("BioSample has deposited runs", n_with(lambda r: sr(r) > 0)),
        ("BioProject has deposited runs", n_with(lambda r: pr(r) > 0)),
        ("run matched by isolate name", n_with(nm)),
        ("Entrez link nuccore to sra", n_with(el)),
        ("reached by any of the run paths",
         n_with(lambda r: sr(r) > 0 or pr(r) > 0 or nm(r) or el(r))),
    ]
    w("### How much of the set each linkage path reaches\n")
    w(md([{"p": p, "n": pct(c, n)} for p, c in paths], ["p", "n"],
         ["path", "records of %d" % n]))
    only_bs = n_with(lambda r: r["biosample"] != "-" and sr(r) > 0)
    w("Following BioSample alone reaches %s of the %d records.\n" % (pct(only_bs, n), n))

    w("### Projects\n")
    byproj = collections.defaultdict(list)
    for r in links:
        byproj[r["bioproject"]].append(r)
    prows = []
    for p, recs in sorted(byproj.items(), key=lambda x: -len(x[1])):
        pruns = [r for r in runs if r["project"] == p]
        plats = sorted({"%s %s" % (r["platform"], r["model"]) for r in pruns})
        libs = sorted({"%s/%s" % (r["strategy"], r["selection"]) for r in pruns})
        matched = sum(1 for r in recs if nm(r))
        prows.append({"p": p if p != "-" else "(no BioProject named)", "k": len(recs), "runs": len(pruns),
                      "plat": "; ".join(plats) or "-", "lib": "; ".join(libs) or "-",
                      "m": matched})
    w(md(prows, ["p", "k", "runs", "plat", "lib", "m"],
         ["project", "variant records", "runs deposited", "platform", "library",
          "records matched to a run by name"]))

    w("## Runs measured at the site\n")
    w("Reads mapped to the record named, codon masked. Primed: alignment starts "
      "within %s nt of the primer site (codon start minus %s); spanning: starts "
      "earlier and covers the codon. Fold: alignment starts in the site window "
      "over the median window of the record.\n" % (cfg["WINDOW"], cfg["SITE_OFFSET"]))
    info = {}
    for line in open(os.path.join(out, "measured_runs.tsv")) if os.path.exists(
            os.path.join(out, "measured_runs.tsv")) else []:
        run, rec, pl, grp = line.rstrip("\n").split("\t")
        info[run] = (rec, grp)
    mrows = []
    for run, (rec, grp) in info.items():
        s = table(os.path.join(out, "measured", run + ".summary.tsv"))
        if not s:
            continue
        s = s[0]
        mrows.append(dict(s, record=rec, group=grp))
    for grp in sorted({r["group"] for r in mrows}):
        w("### %s\n" % grp.replace("_", " "))
        w(md([r for r in mrows if r["group"] == grp],
             ["run", "record", "reads", "mapped", "primed", "primed_residues",
              "spanning", "spanning_residues", "starts_at_site",
              "starts_median_window", "fold"],
             ["run", "reference record", "reads", "mapped", "primed",
              "primed carry", "spanning", "spanning carry", "starts at site",
              "median window", "fold"]))

    w("## Downloaded and removed\n")
    rem = os.path.join(out, "removed_downloads.tsv")
    if os.path.exists(rem):
        rows = [dict(zip(("item", "bytes", "what"), l.rstrip("\n").split("\t")))
                for l in open(rem)]
        w("%d downloads, %.1f MB in all, removed after use. Fetching them again "
          "is one call of `scripts/fetch_reads.py` or `fetch_records.py`.\n" %
          (len(rows), sum(int(r["bytes"]) for r in rows) / 1e6))
        w(md(rows, ["item", "bytes", "what"]))
    open(os.path.join(out, "report.md"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
