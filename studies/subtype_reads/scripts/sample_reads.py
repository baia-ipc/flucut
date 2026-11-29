"""The reads flucut is given for a sample.

A sequenced sample gives its reads (`reads_1`, a file or a directory of
them). flucut counts the subtypes in the first reads of the first file
it reads, so only that file is given to it: the counts are those of a
run on the whole sample.

A simulated sample gives, instead of reads, how they are simulated:

  genome, minor_genome   the genome simulated (a name of the `genomes`
                         table of the dataset) and, for a mix of two
                         strains, the second one (empty or "none": one)
  minor_share            the share of the reads of the second strain
  error_rate             the mean error rate of a read
  seed, minor_seed       the seeds of the simulation of each strain
  mix_seed               the seed of the order of the reads of a mix
  reads_per_segment      the reads of each segment, both strains
  na_reads               optional: the reads of the NA instead (a sample
                         whose NA is scarce)

Each strain is simulated by benchmark/simulation/simulate.py with its
own read names, and the two are joined in an order of their own by
benchmark/simulation/mix_reads.py.
"""

import os
import subprocess
import sys

READS_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".bam")
NA_SEGMENT = 6


def is_simulated(row):
  return bool(row.get("genome"))


def has_minor(row):
  return row.get("minor_genome", "") not in ("", "none")


def first_file(path):
  """The file flucut reads first: the path itself, or the first file of
  reads of a directory in lexicographic order (None if there is none)."""
  if not os.path.isdir(path):
    return path if os.path.exists(path) else None
  names = sorted(n for n in os.listdir(path)
                 if n.endswith(READS_SUFFIXES) and not n.startswith("."))
  return os.path.join(path, names[0]) if names else None


def strain_reads(row):
  """The reads per segment of the major and of the minor strain."""
  total = int(row["reads_per_segment"])
  minor = round(total * float(row["minor_share"])) if has_minor(row) else 0
  return total - minor, minor


def segment_reads(row, n_reads):
  """The --segment-reads value of simulate.py which gives the NA of a
  strain with <n_reads> reads per segment its share of the NA reads of
  the sample ("": the NA as the other segments)."""
  if not row.get("na_reads"):
    return ""
  total = int(row["reads_per_segment"])
  return "%d:%d" % (NA_SEGMENT,
                    round(int(row["na_reads"]) * n_reads / total))


def simulate_command(simulation, fasta, outdir, seed, row, n_reads,
                     prefix):
  command = [sys.executable, "-I", os.path.join(simulation, "simulate.py"),
             fasta, outdir, "--seed", str(seed), "--shuffle",
             "--first-site", "--error-rate", row["error_rate"],
             "--reads-per-segment", str(n_reads)]
  extra = segment_reads(row, n_reads)
  if extra:
    command += ["--segment-reads", extra]
  return command + ["--read-prefix", prefix]


def simulate(row, genomes, simulation, workdir):
  """Simulate the reads of a sample below <workdir>; returns the path
  of its reads. <genomes>: the FASTA file of each genome, by name;
  <simulation>: the directory of simulate.py and mix_reads.py."""
  n_major, n_minor = strain_reads(row)
  major = os.path.join(workdir, "major")
  subprocess.run(simulate_command(simulation, genomes[row["genome"]],
                                  major, row["seed"], row, n_major, "a"),
                 check=True, stdout=subprocess.DEVNULL)
  if n_minor == 0:
    return os.path.join(major, "reads.fastq.gz")
  minor = os.path.join(workdir, "minor")
  subprocess.run(simulate_command(simulation, genomes[row["minor_genome"]],
                                  minor, row["minor_seed"], row, n_minor,
                                  "b"),
                 check=True, stdout=subprocess.DEVNULL)
  mix = os.path.join(workdir, "mix")
  subprocess.run([sys.executable, "-I",
                  os.path.join(simulation, "mix_reads.py"), mix,
                  row["mix_seed"], major, minor],
                 check=True, stdout=subprocess.DEVNULL)
  return os.path.join(mix, "reads.fastq.gz")
