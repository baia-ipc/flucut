#!/usr/bin/env python3
"""Map the untrimmed reads and the reads flucut wrote of each run to the
run's records (minimap2, sorted and indexed with samtools).

For each run of ../samples.tsv: `reads_1` (and `reads_2`) are mapped to the
records `isolate_path`, giving `untrimmed_bam_path`; the reads in
`flucut_dir` (a file for each of `reads_1`, `reads_2`, of the same name)
give `flucut_bam_path`. Nanopore reads are mapped with `-ax map-ont`,
Illumina read pairs with `-ax sr`; unmapped reads are left out. A mapping
already there is not made again.

Usage: python3 map_reads.py <samples.tsv> <minimap2> <samtools>
           [--jobs J] [--threads T]
Run from the root of the data tree.
"""

import argparse
import csv
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor


def reads_of(row, arm):
  if arm == "untrimmed":
    return [row["reads_1"]] + ([row["reads_2"]] if row["reads_2"] else [])
  # flucut writes each file under the name of its input
  return [os.path.join(row["flucut_dir"], os.path.basename(row[c]))
          for c in ("reads_1", "reads_2") if row[c]]


def map_one(row, arm, tools, threads):
  out = row[f"{arm}_bam_path"]
  if os.path.exists(f"{out}.bai"):
    return
  os.makedirs(os.path.dirname(out), exist_ok=True)
  preset = "sr" if row["platform"] == "illumina" else "map-ont"
  minimap2, samtools = tools
  tmp = f"{out}.{os.getpid()}.tmp"
  mm = subprocess.Popen(
      [minimap2, "-ax", preset, "-t", str(threads), row["isolate_path"],
       *reads_of(row, arm)], stdout=subprocess.PIPE,
      stderr=subprocess.DEVNULL)
  subprocess.run([samtools, "sort", "-@", "1", "-o", tmp, "-"],
                 stdin=subprocess.Popen(
                     [samtools, "view", "-b", "-F", "4", "-"],
                     stdin=mm.stdout, stdout=subprocess.PIPE).stdout,
                 check=True)
  if mm.wait():
    raise SystemExit(f"minimap2 failed on {row['sample']} {arm}")
  os.replace(tmp, out)
  subprocess.run([samtools, "index", out], check=True)
  print(f"{row['sample']} {arm}", flush=True)


def main():
  ap = argparse.ArgumentParser()
  ap.add_argument("samples")
  ap.add_argument("minimap2")
  ap.add_argument("samtools")
  ap.add_argument("--jobs", type=int, default=2)
  ap.add_argument("--threads", type=int, default=2)
  a = ap.parse_args()
  with open(a.samples, newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
  work = [(r, arm) for r in rows for arm in ("untrimmed", "flucut")]
  with ThreadPoolExecutor(a.jobs) as pool:
    for f in [pool.submit(map_one, r, arm, (a.minimap2, a.samtools),
                          a.threads) for r, arm in work]:
      f.result()


if __name__ == "__main__":
  main()
