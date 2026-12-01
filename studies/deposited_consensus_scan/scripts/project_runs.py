#!/usr/bin/env python3
"""Step 3b: the runs deposited under the projects and samples of the records.

Reads the table of link_records.py, asks ENA for the runs of every distinct
BioProject and of every BioSample of a record without a BioProject, joins
records to runs by name where the isolate appears in a run's sample or
library name, and writes:

  runs.tsv        every run found: project, sample, names, platform, library
  record_runs.tsv per record: runs of its project, runs of its sample,
                  runs matched by isolate name

Extra projects, given after the three files, are searched too: records are
matched by name against the runs of every project searched, so records that
name no project can still be joined to a run.

Usage: project_runs.py <links.tsv> <runs.tsv> <record_runs.tsv> [project ...]
"""
import csv
import re
import sys
import time

import ncbi

RUN_COLS = ["project", "run", "sample", "sample_alias", "library_name",
            "strategy", "selection", "layout", "platform", "model",
            "read_count"]


def name_tokens(row):
    """Names a run could carry for this record: the isolate, and the
    strain's sample-number field."""
    toks = set()
    for v in (row["isolate"], row["strain"]):
        if v in ("-", ""):
            continue
        toks.add(v.lower())
        parts = v.split("/")
        if len(parts) >= 3:
            toks.add(parts[-2].lower() if re.match(r"^\d{4}$", parts[-1])
                     else parts[-1].lower())
    return {t for t in toks if len(t) >= 6}


def main():
    links = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
    queries = {}
    for r in links:
        if r["bioproject"] != "-":
            queries[r["bioproject"]] = r["bioproject"]
        if r["biosample"] != "-":
            queries[r["biosample"]] = r["bioproject"]
    for extra in sys.argv[4:]:
        queries[extra] = extra
    runs = {}
    for acc, project in sorted(queries.items()):
        for d in ncbi.ena_runs(acc):
            runs[d["run_accession"]] = [
                project if project != "-" else acc, d["run_accession"],
                d["sample_accession"], d["sample_alias"], d["library_name"],
                d["library_strategy"], d["library_selection"],
                d["library_layout"], d["instrument_platform"],
                d["instrument_model"], d["read_count"]]
        time.sleep(0.2)
    with open(sys.argv[2], "w") as o:
        o.write("\t".join(RUN_COLS) + "\n")
        for r in sorted(runs.values()):
            o.write("\t".join(r) + "\n")
    with open(sys.argv[3], "w") as o:
        o.write("accession\tbioproject\tbiosample\tproject_runs\tsample_runs\t"
                "name_matched_runs\n")
        for r in links:
            pr = [x for x in runs.values() if x[0] == r["bioproject"]] \
                if r["bioproject"] != "-" else []
            sr = [x for x in runs.values() if x[2] == r["biosample"]
                  or x[3] == r["biosample"]] if r["biosample"] != "-" else []
            toks = name_tokens(r)
            pool = list(runs.values())
            hits = sorted({x[1] for x in pool
                           if any(t in (x[3] + " " + x[4]).lower() for t in toks)})
            o.write("\t".join([r["accession"], r["bioproject"], r["biosample"],
                    str(len(pr)), str(len(sr)), ",".join(hits) or "-"]) + "\n")


if __name__ == "__main__":
    main()
