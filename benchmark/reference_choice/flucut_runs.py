# (c) 2026 Giorgio Gonnella
"""Run the simulator and flucut for the reference-choice benchmarks."""

import gzip
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(HERE, "..", "..", "eval-tools", "read-simulation")
READ_SIMULATION = os.path.join(PACKAGE, "read-simulation")
sys.path.insert(0, PACKAGE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "eval-tools",
                                "predictions-eval"))


def simulate(genome, outdir, seed, error_rate, reads=400, segment_reads=""):
  """Simulate shuffled reads of a genome (read-simulation simulate)."""
  command = [sys.executable, "-I", READ_SIMULATION, "simulate",
             genome, outdir, "--seed", str(seed), "--shuffle",
             "--first-site",
             "--error-rate", str(error_rate),
             "--reads-per-segment", str(reads)]
  if segment_reads:
    command += ["--segment-reads", segment_reads]
  subprocess.run(command, check=True)


def first_reads(reads, n, path):
  """Write the first n reads of a gzipped FASTQ file to path."""
  with gzip.open(reads, "rt") as f, gzip.open(path, "wt") as out:
    for _ in range(4 * n):
      out.write(f.readline())


def flucut(program, reads, references, outdir):
  """Run flucut on the reads against the references; returns its log
  (with the debug messages) and the path of the trimmed reads."""
  result = subprocess.run(
      [program, "-D", "--chimeras", "keep", "-j", "1", "-r", references,
       "-o", outdir, reads],
      stderr=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True)
  if result.returncode != 0:
    sys.exit("flucut failed on %s:\n%s" % (reads, result.stderr[-2000:]))
  name = re.sub(r"\.fastq\.gz$", "", os.path.basename(reads))
  return result.stderr, os.path.join(outdir, name + ".fastq.gz")


# the subtype in a FASTA description: the first H<n>N<n> anywhere in
# it, as reference_parse_subtype() of
# src/seq/references/reference-subtype.c reads it (not only where
# enclosed in parentheses, which is the usual but not the only case)
SUBTYPE = re.compile(r"H\d+N\d+")


def reference_subtypes(references):
  """The subtype in the description of each reference, by name."""
  subtypes = {}
  for line in open(references):
    if line.startswith(">"):
      m = SUBTYPE.search(line)
      subtypes[line[1:].split()[0]] = m.group(0) if m else "unknown"
  return subtypes


def split_by_subtype(references, outdir):
  """Write the references of each subtype to a file of their own (one
  reference for each segment); returns the paths by subtype."""
  os.makedirs(outdir, exist_ok=True)
  records = {}
  for record in open(references).read().split(">")[1:]:
    m = SUBTYPE.search(record.split("\n", 1)[0])
    if m:
      records.setdefault(m.group(0), []).append(">" + record)
  paths = {}
  for subtype, subtype_records in sorted(records.items()):
    paths[subtype] = os.path.join(outdir, subtype + ".fasta")
    with open(paths[subtype], "w") as f:
      f.write("".join(subtype_records))
  return paths
