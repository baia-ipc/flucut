"""What produced the numbers: programs, versions, data, seeds, machine.

Run from the study directory with the programs in the PATH (run.sh
versions). Writes a TSV table on the standard output: item, value.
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


def main():
  env = os.environ
  rows = [("date", run("date -u +%FT%TZ")),
          ("flucut_commit", read("bin/flucut.commit")),
          ("flucut_version", run("flucut --version")),
          ("benchmark_scripts_commit", read("bin/benchmark/commit"))]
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
  irma_home = env.get("IRMA_HOME", "NA")
  irma = first_match(run(os.path.join(irma_home, "IRMA")),
                     r"\(IRMA\), v([0-9.]+)")
  rows.append(("irma", "%s, %s" % (irma, irma_home)))
  rows += [
      ("genome_far", "make-genome.sh, fetched %s"
       % read("genomes/far/fetch_date.txt")),
      ("genome_near", "%s (%s), md5 %s" % (
          env.get("NEAR_RUN", "NA"), env.get("NEAR_READS", "NA"),
          md5(env["NEAR_READS"]) if os.path.exists(
              env.get("NEAR_READS", "")) else "NA")),
      ("seeds", env.get("SEEDS", "NA")),
      ("tuning_seed", env.get("TUNING_SEED", "NA")),
      ("error_rates", env.get("ERROR_RATES", "NA")),
      ("threads", env.get("THREADS", "NA")),
  ]
  if os.path.exists("timings/machine.tsv"):
    for line in open("timings/machine.tsv").read().splitlines()[1:]:
      item, _, value = line.partition("\t")
      rows.append(("timings_" + item, value))
  print("item\tvalue")
  for item, value in rows:
    print("%s\t%s" % (item, " ".join(value.split())))


if __name__ == "__main__":
  if len(sys.argv) != 1:
    sys.exit(__doc__)
  main()
