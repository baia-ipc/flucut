# (c) 2026 Giorgio Gonnella
"""Running ReSeq and reading its read pairs.

ReSeq (illuminaPE mode) cuts fragments from each contig and reads both
ends with the errors and qualities of a profile. It names a pair

  ReseqRead<n>_<m>:<5' end of read 1>:<contig>:<5' end of read 2>:0:1337:1337
      <CIGAR> E<errors>

(positions 1-based on the contig; the CIGAR of each read follows its
name, so mate 1 and mate 2 differ there), so the origin of every pair
is read from its names (illumina_pairs.py).
"""

import os
import subprocess


def run_reseq(args, contigs_fasta, n_pairs, seed, workdir):
  """ReSeq on the contigs: the FASTQ files of the first and second reads
  (in <workdir>); ReSeq makes about 90% of the pairs asked."""
  r1, r2 = os.path.join(workdir, "r1.fq"), os.path.join(workdir, "r2.fq")
  log = os.path.join(workdir, "reseq.log")
  command = [args.reseq, "illuminaPE", "-j", str(args.threads),
             "-s", args.profile, "-R", contigs_fasta,
             "--numReads", str(n_pairs), "--seed", str(seed),
             "-1", r1, "-2", r2]
  with open(log, "w") as f:
    done = subprocess.run(command, stdout=f, stderr=subprocess.STDOUT)
  if done.returncode != 0:
    with open(log) as f:
      tail = "".join(f.readlines()[-3:])
    raise SystemExit("reseq failed (%d):\n%s" % (done.returncode, tail))
  return r1, r2


def read_fastq(path):
  """The (header, sequence, quality) of each record of a FASTQ file."""
  with open(path) as f:
    while True:
      header = f.readline().rstrip("\n")
      if not header:
        return
      seq = f.readline().rstrip("\n")
      f.readline()
      yield header, seq, f.readline().rstrip("\n")


def read_pairs(r1, r2):
  """The pairs of two FASTQ files, as (first record, second record)."""
  return list(zip(read_fastq(r1), read_fastq(r2)))
