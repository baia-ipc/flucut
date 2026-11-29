"""Write the reads of a pair of trimmed files without the pairs of which
a read is in flucut's class deletion (tag ct:Z:deletion in its title;
the flanks flucut cut a deletion read into, <name>_j1, <name>_j2 ..., are
counted under <name>).

Usage: python drop_deletion_pairs.py <r1> <r2> <out prefix>
Output: <out prefix>_1.fastq.gz, <out prefix>_2.fastq.gz; on stdout the
records read and written per file, and the pairs dropped.
"""
import gzip
import re
import sys

from predictions_eval.flucut_names import CT_DELETION

PIECE = re.compile(r"_j\d+$")


def records(path):
  with gzip.open(path, "rt") as f:
    while True:
      lines = [f.readline() for _ in range(4)]
      if not lines[0]:
        return
      yield lines


def key(title):
  return PIECE.sub("", title[1:].split(None, 1)[0])


def main(r1, r2, prefix):
  dropped = set()
  for path in (r1, r2):
    for rec in records(path):
      if "\tct:Z:" + CT_DELETION in rec[0]:
        dropped.add(key(rec[0]))
  print("file\trecords_in\trecords_out\tpairs_dropped")
  for i, path in ((1, r1), (2, r2)):
    n_in = n_out = 0
    with gzip.open("%s_%d.fastq.gz" % (prefix, i), "wt",
           compresslevel=4) as out:
      for rec in records(path):
        n_in += 1
        if key(rec[0]) in dropped:
          continue
        n_out += 1
        out.writelines(rec)
    print("%d\t%d\t%d\t%d" % (i, n_in, n_out, len(dropped)))


if __name__ == "__main__":
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(*sys.argv[1:])
