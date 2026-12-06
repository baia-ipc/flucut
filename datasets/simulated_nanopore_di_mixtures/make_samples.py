#!/usr/bin/env python3
"""The samples of the dataset: samples.tsv, with the paths of the reads and
of their truth (the files make_reads.sh writes).

Usage:
  make_samples.py <genomes.tsv> <reads> <seed> <mixture>...

One sample per genome, share of DI reads (a mixture, in %) and DI genome
(di: DIPScan's; di2: the same with a second, short deletion); a mixture
of 0 has no DI read, one sample per genome. <reads> reads of the segment
with the deletion per sample, split between the full and the DI genome
by the mixture. Each sample gets its own seed, from <seed> and its name.
"""

import csv
import sys
import zlib

DATASET = "simulated_nanopore_di_mixtures"


def main():
  genomes, reads, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
  mixtures = [int(m) for m in sys.argv[4:]]
  with open(genomes) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
  out = ["\t".join(["sample", "genome", "mixture", "variant", "segment",
                    "reads_full", "reads_di", "seed", "reads_1",
                    "read_truth_path"])]
  for g in rows:
    for m in mixtures:
      for variant in (["none"] if m == 0 else ["di", "di2"]):
        name = f"{g['genome']}_{m:02d}_{variant}"
        di = round(reads * m / 100)
        path = f"datasets/{DATASET}/readsets/{name}"
        s = zlib.crc32(f"{seed}:{name}".encode()) & 0x7fffffff
        out.append("\t".join(str(v) for v in (
            name, g["genome"], m, variant, g["segment_number"],
            reads - di, di, s, f"{path}/reads.fastq.gz",
            f"{path}/truth.tsv.gz")))
  print("\n".join(out))


if __name__ == "__main__":
  main()
