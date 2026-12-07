# (c) 2026 Giorgio Gonnella
"""Simulate Illumina read pairs of the influenza multisegment RT-PCR.

The amplicons are those of `read-simulation simulate` (the primers of
the scheme with their tails, internal priming, breaks), without flanks
or barcodes. ReSeq then plays the sequencer: it fragments each amplicon
at random, as tagmentation or shearing does, so only the fragments near
an end of an amplicon hold primer bases, and reads both ends of every
fragment with the errors and qualities of a profile made from a real run
(see README.md). The read length is that of the profile unless
--read-length cuts it.

Outputs, in <outdir>:
  reads_1.fastq.gz, reads_2.fastq.gz   the read pairs (one name p000001...
                   for both reads of a pair), in random order
  pairs.tsv.gz     for each pair: its amplicon, segment, kind and
                   category, start and end of the fragment on the amplicon
                   (the span of both reads), the strand of read 1, the
                   interval and length of each read, the primer and tail
                   bases of each end the reads cover and which primers
                   the pair contains (left, right, both, none)
  amplicons.tsv.gz the origin of every base of each amplicon (the labels
                   of truth.py), ends.tsv.gz its ends, amplicons.fasta
                   its sequence, genome.fasta the genome, sites.tsv the
                   internal priming sites

Usage:
  read-simulation simulate-illumina <genome.fasta> <outdir> --profile P \\
      [--pairs N] [--read-length L] [--seed S]
"""

import gzip
import os
import random
import shutil
import tempfile

from .fasta import read_fasta
from .illumina_amplicons import build_contigs, write_contigs, write_truth
from .illumina_options import build_parser
from .illumina_pairs import PAIR_COLUMNS, pair_row
from .reseq_run import read_pairs, run_reseq
from .simulate import build_setup, write_sites

# ReSeq makes about 90% of the pairs asked; ask more, then keep a sample
OVERASK = 1.2
MAX_RUNS = 4


def sample_pairs(args, contigs, n_pairs, workdir, rng):
  """Exactly <n_pairs> read pairs of ReSeq, chosen at random (ReSeq is
  asked again for more if it made too few)."""
  fasta = os.path.join(workdir, "amplicons.fasta")
  write_contigs(fasta, contigs)
  ask = int(n_pairs * OVERASK) + 20
  for run in range(MAX_RUNS):
    r1, r2 = run_reseq(args, fasta, ask, args.seed + run, workdir)
    pairs = read_pairs(r1, r2)
    if len(pairs) >= n_pairs:
      return rng.sample(pairs, n_pairs)
    ask = int(ask * n_pairs / max(len(pairs), 1) * 1.1) + 20
  raise SystemExit("ReSeq made only %d of %d pairs" % (len(pairs), n_pairs))


def check_read_length(args, pairs):
  longest = max(len(rec[1]) for pair in pairs for rec in pair)
  if args.read_length > longest:
    raise SystemExit("the profile gives reads of at most %d bases, not "
                     "%d: make a profile from a run with longer reads"
                     % (longest, args.read_length))


def write_pairs(args, outdir, pairs, contigs):
  """reads_1/2.fastq.gz and pairs.tsv.gz of the chosen ReSeq pairs."""
  by_name = {c.name: c for c in contigs}
  cut = args.read_length or None
  with gzip.open(os.path.join(outdir, "reads_1.fastq.gz"), "wt") as f1, \
       gzip.open(os.path.join(outdir, "reads_2.fastq.gz"), "wt") as f2, \
       gzip.open(os.path.join(outdir, "pairs.tsv.gz"), "wt") as table:
    table.write("\t".join(PAIR_COLUMNS) + "\n")
    for n, (rec1, rec2) in enumerate(pairs, 1):
      name = "p%06d" % n
      lengths = []
      for f, (_, seq, qual) in ((f1, rec1), (f2, rec2)):
        f.write("@%s\n%s\n+\n%s\n" % (name, seq[:cut], qual[:cut]))
        lengths.append(len(seq[:cut]))
      contig = by_name[rec1[0].split(":")[2]]
      table.write("\t".join(map(str, pair_row(name, contig, rec1, rec2,
                                              *lengths))) + "\n")


def main(argv=None):
  args = build_parser().parse_args(argv)
  if shutil.which(args.reseq) is None:
    raise SystemExit("reseq not found: install it (mamba install -c "
                     "bioconda reseq) or give its path with --reseq")
  rng = random.Random(args.seed)
  genome = read_fasta(args.genome)
  os.makedirs(args.outdir, exist_ok=True)
  segments, setup = build_setup(args, genome)
  contigs = build_contigs(setup, args.amplicons_per_segment, rng)
  n_pairs = args.pairs_per_amplicon * len(contigs) or args.pairs
  write_sites(args.outdir, segments)
  shutil.copy(args.genome, os.path.join(args.outdir, "genome.fasta"))
  write_truth(args.outdir, contigs)
  with tempfile.TemporaryDirectory(dir=args.outdir) as workdir:
    pairs = sample_pairs(args, contigs, n_pairs, workdir, rng)
    shutil.copy(os.path.join(workdir, "amplicons.fasta"), args.outdir)
  check_read_length(args, pairs)
  write_pairs(args, args.outdir, pairs, contigs)


if __name__ == "__main__":
  main()
