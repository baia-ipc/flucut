#!/usr/bin/env python3
"""Step 3a: read the links of the variant records out of their GenBank entries.

Per record: BioProject, BioSample, isolate, strain, host, collection date,
sequencing technology (the structured comment), and the number of SRA links
Entrez holds for it (elink nuccore -> sra).

Usage: link_records.py <accessions.txt> <out.tsv>
"""
import re
import sys
import time

import ncbi

COLS = ["accession", "bioproject", "biosample", "isolate", "strain", "host",
        "collection_date", "technology", "entrez_sra_links"]


def main():
    accessions = [l.strip() for l in open(sys.argv[1]) if l.strip()]
    text = ""
    for i in range(0, len(accessions), 50):
        text += ncbi.efetch_ids("nuccore", accessions[i:i + 50], "gb")
        time.sleep(0.4)
    uids = ncbi.accessions_to_uids(accessions)
    links = ncbi.elink_counts("nuccore", "sra", sorted(set(uids.values())))
    rows = []
    for rec in text.split("\n//\n"):
        v = re.search(r"VERSION\s+(\S+)", rec)
        if not v:
            continue
        link = {}
        for name in ("BioProject", "BioSample"):
            m = re.search(name + r":\s*(\S+)", rec)
            link[name] = m.group(1) if m else "-"
        tech = re.search(r"Sequencing Technology\s*::\s*(.+)", rec)
        acc = v.group(1)
        rows.append([acc, link["BioProject"], link["BioSample"],
                     ncbi.qualifier(rec, "isolate") or "-",
                     ncbi.qualifier(rec, "strain") or "-",
                     ncbi.qualifier(rec, "host") or "-",
                     ncbi.qualifier(rec, "collection_date") or "-",
                     tech.group(1).strip() if tech else "-",
                     str(links.get(uids.get(acc), 0))])
    with open(sys.argv[2], "w") as o:
        o.write("\t".join(COLS) + "\n")
        for r in sorted(rows):
            o.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
