"""Run flucut on every sample of the dataset and keep what it reports
about the subtypes.

For each sample, the reads (simulated_samples.py: the first file of a
sequenced sample, or the simulated reads) are given to flucut with its
messages at the debug level (-D), one thread (-j 1), the options of the
sample (`flucut_options`) and, if the dataset names one, the reference
set `flucut_references` (-r). Kept in <workdir>/<sample>/:
flucut_summary.json, messages.log.gz, subtypes.tsv (the rows of
flucut_output.subtype_rows) and agreement.tsv (those of
flucut_output.agreement_rows). The trimmed and the simulated reads are
removed. A sample whose subtypes.tsv exists is not run again.

Usage:
  run_samples.py <dataset.yaml> <flucut> <read-simulation> <workdir> <jobs>
"""

import gzip
import json
import multiprocessing
import os
import shlex
import shutil
import subprocess
import sys

import flucut_output
import simulated_samples
from studylib.dataset import Dataset, DatasetError, read_table


def sample_dir(workdir, sample):
  return os.path.join(workdir, sample)


def write_rows(path, rows):
  with open(path + ".part", "w") as f:
    for row in rows:
      f.write("\t".join(row) + "\n")
  os.rename(path + ".part", path)


def run_flucut(program, reads, references, options, outdir):
  """flucut on <reads>; returns its messages, or raises."""
  command = [program, "-D", "-j", "1"] + shlex.split(options)
  if references:
    command += ["-r", references]
  command += ["-o", outdir, reads]
  result = subprocess.run(command, stderr=subprocess.PIPE,
                          stdout=subprocess.DEVNULL, text=True)
  if result.returncode != 0:
    raise RuntimeError("flucut failed:\n" + result.stderr[-2000:])
  return result.stderr


def run(task):
  """Run one sample; returns None, or a message saying why it failed."""
  try:
    return run_sample(*task)
  except (OSError, RuntimeError, ValueError,
          subprocess.CalledProcessError) as e:
    return "%s: %s" % (task[0]["sample"], e)


def run_sample(row, program, references, genomes, read_simulation, workdir):
  """Simulate or find the reads of a sample, run flucut on them and keep
  its output; returns None, or a message saying why it was not run."""
  out = sample_dir(workdir, row["sample"])
  if os.path.exists(os.path.join(out, "subtypes.tsv")):
    return None
  scratch = os.path.join(out, "scratch")
  shutil.rmtree(out, ignore_errors=True)
  os.makedirs(scratch)
  if simulated_samples.is_simulated(row):
    reads = simulated_samples.simulate(row, genomes, read_simulation,
                                  os.path.join(scratch, "reads"))
  else:
    reads = simulated_samples.first_file(row["reads_1"])
    if reads is None:
      return "%s: no reads at %s" % (row["sample"], row["reads_1"])
  messages = run_flucut(program, reads, references,
                        row.get("flucut_options", ""),
                        os.path.join(scratch, "flucut"))
  shutil.move(os.path.join(scratch, "flucut", "flucut_summary.json"), out)
  with gzip.open(os.path.join(out, "messages.log.gz"), "wt") as f:
    f.write(messages)
  with open(os.path.join(out, "reads_file.txt"), "w") as f:
    f.write(("simulated" if simulated_samples.is_simulated(row) else reads)
            + "\n")
  shutil.rmtree(scratch)
  subtypes = flucut_output.reference_subtypes(
      references or flucut_output.references_used(messages))
  write_rows(os.path.join(out, "agreement.tsv"),
             flucut_output.agreement_rows(messages, subtypes))
  with open(os.path.join(out, "flucut_summary.json")) as f:
    summary = json.load(f)
  write_rows(os.path.join(out, "subtypes.tsv"),
             flucut_output.subtype_rows(summary))
  return None


def genome_files(dataset):
  """The FASTA file of each genome of the `genomes` table, by name: its
  `fasta` column names the file in the directory `genome_fastas` (the
  data tree)."""
  if not any(simulated_samples.is_simulated(r) for r in dataset.samples):
    return {}
  _, rows = read_table(dataset.get("resources.genomes"))
  base = dataset.get("resources.genome_fastas")
  return {r["genome"]: os.path.join(base, r["fasta"]) for r in rows}


def references_of(dataset):
  try:
    return dataset.get("resources.flucut_references")
  except DatasetError:
    return None


def main():
  if len(sys.argv) != 6:
    sys.exit(__doc__)
  path, program, read_simulation, workdir, jobs = sys.argv[1:]
  dataset = Dataset(path)
  genomes = genome_files(dataset)
  references = references_of(dataset)
  tasks = [(row, program, references, genomes, read_simulation, workdir)
           for row in dataset.samples]
  failed = 0
  with multiprocessing.Pool(int(jobs)) as pool:
    for message in pool.imap_unordered(run, tasks):
      if message:
        print(message, file=sys.stderr)
        failed += 1
  print("%d samples, %d failed" % (len(tasks), failed), file=sys.stderr)
  if failed:
    sys.exit(1)


if __name__ == "__main__":
  main()
