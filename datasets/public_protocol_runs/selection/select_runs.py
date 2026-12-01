#!/usr/bin/env python3
"""Rebuild the candidate table for the runs chosen so that the protocol varies.

Usage: select_runs.py [out.tsv]

This encodes the queries and the admission rule of the selection made on
2026-11-28, so the table can be checked and extended. It is a
reconstruction of work that was done interactively, not a transcript of
it: the queries and the rule are the ones used, but the order in which
projects were looked at is not reproduced. `runs.tsv` beside it is the result
that was kept; running this again will give a superset, because SRA
grows.

What it does

  1. Finds candidate projects two ways:
       - free text for the primer names, which is where the scheme of a
         project is stated (SRA has no field for it);
       - free text for the ONT kit and chemistry names, which is the
         only place flow-cell chemistry is ever recorded.
  2. For each project, reads the design description of its experiments
     and groups the runs by it. A project whose runs differ in design
     description is a project whose runs differ in protocol; that is
     how the three primer arms of PRJNA1416438 were found.
  3. Applies the admission rule below and prints one row per run.

The admission rule

  - influenza A, H5N1. The internal Uni12 site in the fusion peptide is
    specific to H5 (see README.md here), so the measurement is undefined
    for other subtypes and they are not candidates.
  - the primer scheme must be stated in the design description of the
    experiment, not inferred from the reads. A run whose scheme is not
    stated may still be used as a supporting observation, and is kept
    with primer_scheme "not established" rather than dropped, so that
    the choice is visible.
  - chemistry is taken from a kit or flow-cell name in the design
    description where there is one (SQK-LSK109 implies R9.4.1,
    SQK-RBK114 and SQK-NBD114 imply R10.4.1). It is recorded as stated
    or left empty; it is never inferred from the data.
  - a run with fewer than 20000 reads is not taken, as the codon counts
    at one site become too small to compare.
"""

import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA = "https://www.ebi.ac.uk/ena/portal/api/"

# the free-text queries: primer names, then kit and chemistry names
PRIMER_TERMS = ["MBTuni", "Uni12", "multisegment RT-PCR", "Opti IAV"]
CHEMISTRY_TERMS = ["R9.4.1", "R10.4.1", "SQK-LSK109", "SQK-LSK114",
                   "SQK-NBD114", "SQK-RBK114", "FLO-MIN106", "Dorado"]

MIN_READS = 20000


def get(url, tries=4):
    for _ in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as f:
                return f.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(3)
    return ""


def projects_for(term):
    """The BioProjects whose SRA records match a free-text term."""
    q = urllib.parse.quote(f'{term} AND "Influenza A virus"[Organism]')
    js = get(EUTILS + f"esearch.fcgi?db=sra&term={q}&usehistory=y&retmode=json")
    m = re.search(r'"webenv":"([^"]+)"', js), re.search(r'"querykey":"([^"]+)"', js)
    if not all(m):
        return set()
    time.sleep(0.4)
    csv = get(EUTILS + "efetch.fcgi?db=sra&rettype=runinfo&retmode=csv"
              f"&WebEnv={m[0].group(1)}&query_key={m[1].group(1)}")
    out = set()
    for line in csv.splitlines()[1:]:
        f = line.split(",")
        if len(f) > 21 and f[0][:3] in ("SRR", "ERR", "DRR"):
            out.add(f[21])
    return out


def runs_of(project):
    """Each run of a project with the design description of its experiment."""
    q = urllib.parse.quote(project + "[BioProject]")
    js = get(EUTILS + f"esearch.fcgi?db=sra&term={q}&usehistory=y&retmode=json")
    we = re.search(r'"webenv":"([^"]+)"', js)
    qk = re.search(r'"querykey":"([^"]+)"', js)
    if not (we and qk):
        return []
    time.sleep(0.4)
    xml = get(EUTILS + "efetch.fcgi?db=sra&rettype=xml"
              f"&WebEnv={we.group(1)}&query_key={qk.group(1)}")
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return []
    out = []
    for pkg in root.findall("EXPERIMENT_PACKAGE"):
        def text(tag):
            n = pkg.find(".//" + tag)
            return " ".join(n.text.split()) if n is not None and n.text else ""
        design = text("DESIGN_DESCRIPTION")
        model = text("INSTRUMENT_MODEL")
        sample = pkg.find(".//SAMPLE")
        alias = sample.get("alias") if sample is not None else ""
        biosample = ""
        for ext in pkg.findall(".//SAMPLE/IDENTIFIERS/EXTERNAL_ID"):
            if ext.get("namespace") == "BioSample":
                biosample = ext.text
        for run in pkg.findall(".//RUN"):
            out.append({
                "run": run.get("accession"), "project": project,
                "design": design, "instrument": model,
                "sample": alias, "biosample": biosample,
            })
    return out


def read_counts(project):
    """run -> read count, from ENA (SRA runinfo also carries it)."""
    tsv = get(ENA + f"filereport?accession={project}&result=read_run"
              "&fields=run_accession,read_count&format=tsv")
    out = {}
    for line in tsv.splitlines()[1:]:
        f = line.split("\t")
        if len(f) >= 2 and f[1].isdigit():
            out[f[0]] = int(f[1])
    return out


def scheme_of(design):
    """The primer scheme a design description states, or None."""
    d = design.lower()
    for key, name in (("mbtuni", "MBTuni IAV primers"),
                      ("opti", "Opti IAV primers"),
                      ("universal iav", "universal IAV primers"),
                      ("uni12", "Uni12 primers"),
                      ("random", "random cDNA, no Uni12")):
        if key in d:
            return name
    return None


def chemistry_of(design):
    """The flow-cell chemistry a design description states, or None."""
    if re.search(r"R10\.4|SQK-RBK114|SQK-NBD114|SQK-LSK114", design, re.I):
        return "R10.4.1"
    if re.search(r"R9\.4|FLO-MIN106|SQK-LSK109|SQK-PCB109", design, re.I):
        return "R9.4.1"
    return None


def main():
    out = open(sys.argv[1], "w") if len(sys.argv) > 1 else sys.stdout
    found = set()
    for term in PRIMER_TERMS + CHEMISTRY_TERMS:
        found |= projects_for(term)
        time.sleep(0.4)
    print(f"# {len(found)} candidate projects", file=sys.stderr)

    cols = ["run", "project", "instrument", "primer_scheme", "chemistry",
            "sample", "biosample", "reads", "admitted", "design"]
    out.write("\t".join(cols) + "\n")
    for project in sorted(found):
        counts = read_counts(project)
        time.sleep(0.3)
        for r in runs_of(project):
            n = counts.get(r["run"], 0)
            scheme = scheme_of(r["design"])
            chem = chemistry_of(r["design"])
            admitted = "yes" if (scheme and n >= MIN_READS) else "no"
            out.write("\t".join([
                r["run"], r["project"], r["instrument"],
                scheme or "not established", chem or "",
                r["sample"], r["biosample"], str(n), admitted,
                r["design"][:200],
            ]) + "\n")
        time.sleep(0.3)


if __name__ == "__main__":
    main()
