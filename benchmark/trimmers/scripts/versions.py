"""What produced the numbers: programs, versions, genomes, seeds, machine.

Usage: versions.py <output dir>
Run by run.sh versions, with the programs in the PATH and in the
environment: BUILTIN (flucut's built-in references), IRMA, GENOMES (the
genome table of the dataset: label, source), SEEDS, TUNING_SEED,
ERROR_RATES, THREADS. Reads <output dir>/work/bin/flucut.commit and
<output dir>/results/timings/machine.tsv, and writes a TSV table on the
standard output: item, value.
"""

import hashlib
import os
import re
import subprocess
import sys


def run(command):
  try:
    p = subprocess.run(command, shell=True, capture_output=True, text=True,
                       timeout=120)
    return (p.stdout + p.stderr).strip()
  except subprocess.TimeoutExpired:
    return "NA"


def first_match(text, pattern):
  m = re.search(pattern, text)
  return m.group(1) if m else "NA"


def read(path, default="NA"):
  try:
    with open(path) as f:
      return f.read().strip()
  except OSError:
    return default


def md5(path):
  h = hashlib.md5()
  with open(path, "rb") as f:
    h.update(f.read())
  return h.hexdigest()


def genome_rows(path):
  """(genome_<label>, its source) of each genome of the dataset"""
  rows = []
  with open(path) as f:
    header = f.readline().rstrip("\n").split("\t")
    for line in f:
      if line.startswith("#") or not line.strip():
        continue
      row = dict(zip(header, line.rstrip("\n").split("\t")))
      rows.append(("genome_" + row["label"], row["source"]))
  return rows


def main(out):
  env = os.environ
  rows = [("date", run("date -u +%FT%TZ")),
          ("flucut_commit", read(os.path.join(out, "work", "bin",
                                              "flucut.commit"))),
          ("flucut_version", run("flucut --version"))]
  refs = env.get("BUILTIN", "")
  if os.path.exists(refs):
    n = sum(1 for l in open(refs) if l.startswith(">"))
    rows.append(("builtin_references", "%s (%d records, md5 %s)" % (
        os.path.basename(refs), n, md5(refs))))
  rows += [
      ("cutadapt", run("cutadapt --version")),
      ("bbduk", first_match(run("bbduk.sh -Xmx64m --version"),
                            r"BBTools version (\S+)")),
      ("irma_core", run("irma-core --version")),
      ("porechop_abi", run("porechop_abi --version")),
      ("dorado", run("dorado --version 2>&1 | tail -1")),
      ("fastp", run("fastp --version")),
      ("fastplong", run("fastplong --version")),
      ("ivar", first_match(run("ivar version"), r"iVar version (\S+)")),
      ("samtools", first_match(run("samtools --version"),
                               r"samtools (\S+)")),
      ("minimap2", run("minimap2 --version")),
      ("barbell", first_match(run("barbell --version"),
                              r"barbell (\S+)")),
      ("python", run("python --version")),
  ]
  irma = env.get("IRMA", "NA")
  version = first_match(run(irma), r"\(IRMA\), v([0-9.]+)")
  rows.append(("irma", "%s, %s" % (version, os.path.dirname(irma))))
  rows += genome_rows(env["GENOMES"])
  rows += [
      ("seeds", env.get("SEEDS", "NA")),
      ("tuning_seed", env.get("TUNING_SEED", "NA")),
      ("error_rates", env.get("ERROR_RATES", "NA")),
      ("threads", env.get("THREADS", "NA")),
  ]
  machine = os.path.join(out, "results", "timings", "machine.tsv")
  if os.path.exists(machine):
    for line in open(machine).read().splitlines()[1:]:
      item, _, value = line.partition("\t")
      rows.append(("timings_" + item, value))
  print("item\tvalue")
  for item, value in rows:
    print("%s\t%s" % (item, " ".join(value.split())))


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
