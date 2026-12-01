#!/usr/bin/env python3
"""Download the first reads of a run from ENA, as plain FASTQ.

Usage: fetch_reads.py <run> <max-reads> <out-dir>
       fetch_reads.py --record <accession>     (FASTA of one record, to stdout)
Writes <out-dir>/<run>_1.fastq (and _2.fastq for pairs), the first
<max-reads> reads of each file, and prints the paths. 0 means all reads.
"""
import gzip
import sys
import urllib.request

import ncbi


def main():
    if sys.argv[1] == "--record":
        sys.stdout.write(ncbi.efetch_ids("nuccore", [sys.argv[2]], "fasta"))
        return
    run, limit, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    info = ncbi.ena_runs(run)
    urls = [u for u in (info[0]["fastq_ftp"].split(";") if info else []) if u]
    if not urls:
        sys.exit("no fastq for " + run)
    for u in urls:
        name = u.rsplit("/", 1)[1].replace(".fastq.gz", ".fastq")
        if name.count("_") == 0:
            name = name.replace(".fastq", "_1.fastq")
        path = "%s/%s" % (out, name)
        with urllib.request.urlopen("https://" + u, timeout=300) as f, \
                gzip.GzipFile(fileobj=f) as g, open(path, "wb") as o:
            for i, line in enumerate(g):
                if limit and i >= 4 * limit:
                    break
                o.write(line)
        print(path)


if __name__ == "__main__":
    main()
