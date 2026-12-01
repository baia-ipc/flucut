#!/usr/bin/env python3
"""Step 1: fetch the nucleotide records of a query and record the query.

Usage: fetch_records.py <query> <out.fasta> <query.tsv>

query.tsv gets one row: query, date (UTC), number of records found, number
fetched. Re-running on another day gives another count; that is expected.
"""
import datetime
import sys
import time

import ncbi


def main():
    query, out_fa, out_tsv = sys.argv[1:4]
    webenv, key, count = ncbi.esearch("nuccore", query)
    when = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    n = 0
    with open(out_fa, "w") as o:
        for start in range(0, count, 500):
            text = ncbi.efetch_history("nuccore", webenv, key, start, 500, "fasta")
            o.write(text)
            n += text.count("\n>") + (1 if text.startswith(">") else 0)
            print("fetched", min(start + 500, count), "of", count, file=sys.stderr)
            time.sleep(0.4)
    with open(out_tsv, "w") as o:
        o.write("query\tdate\tfound\tfetched\n%s\t%s\t%d\t%d\n" % (query, when, count, n))


if __name__ == "__main__":
    main()
