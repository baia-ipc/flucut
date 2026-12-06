#!/usr/bin/env python3
"""
Name the subtype of every sample with flucut, from the reads: flucut is
run on the reads of each sample and only the subtype it reports is
kept, with the references it chose for the HA and the NA. The trimmed
reads are written to a working directory and removed again; the
results of the pipeline are not touched.

The build of flucut and the reference set are those given here, not the
ones the pipeline used for the I351K analysis: the subtype depends on
the references, and the set built from the seed sequences of IRMA
(scripts/irma_references.py of the flucut repository) names the
subtypes of a sample closest to what IRMA calls them.

Usage:
    flucut_subtypes.py [options]

Options:
    --summary <dir>    Stored table samples.tsv [default: results/summary].
    --flucut <path>    flucut to run [default: ../code/bin/flucut].
    --references <f>   Reference set
                       [default: ~/.cache/flucut/irma-flu-references.fasta].
    --samples <ids>    Comma-separated sample ids, instead of every sample.
    --workdir <dir>    Where the trimmed reads are written and then
                       removed [default: results/summary/flucut_subtypes].
    --jobs <n>         Samples at a time [default: 6].
    --threads <n>      Threads of each flucut run [default: 8].
    -o --out <f>       Output table
                       [default: results/summary/flucut_subtypes.tsv].
    -h --help          Show this help message and exit.
    -V --version       Show the script version and exit.
    -v --verbose       Enable verbose logging.
    -q --quiet         Suppress log output.
"""

import json
import os
import shutil
import subprocess
import sys
from multiprocessing import Pool

import pandas as pd
from docopt import docopt
from loguru import logger

VERSION = "1.0"


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def flucut_version(flucut: str) -> str:
    """The version of flucut, with its commit when it comes from a clone
    of the repository."""
    out = subprocess.run([flucut, "--version"], capture_output=True,
                         text=True)
    version = out.stdout.strip() or out.stderr.strip()
    commit = subprocess.run(
        ["git", "-C", os.path.dirname(os.path.abspath(flucut)),
         "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    return f"{version} ({commit.stdout.strip()})" if commit.returncode == 0 \
        else version


def segment_reference(summary: dict, gene: str) -> str:
    for segment in summary.get("segments", []):
        if segment.get("gene", "").startswith(gene):
            return segment.get("reference", "")
    return ""


def name_sample(task: tuple) -> dict:
    """flucut on the reads of one sample; the subtype it reports."""
    sid, reads, flucut, references, workdir, threads = task
    folder = os.path.join(workdir, sid.replace("/", "_"))
    os.makedirs(folder, exist_ok=True)
    log = os.path.join(folder, "flucut.log")
    with open(log, "w") as handle:
        done = subprocess.run([flucut, "-j", str(threads), "-r", references,
                               "-o", folder, reads], stdout=handle,
                              stderr=handle)
    found = {}
    path = os.path.join(folder, "flucut_summary.json")
    if done.returncode == 0 and os.path.exists(path):
        with open(path) as handle:
            found = json.load(handle)["all"]["sample"]
    else:
        logger.warning(f"{sid}: flucut failed, see {log}")
        shutil.copy(log, os.path.join(workdir, f"{sid.replace('/', '_')}"
                                               f".failed.log"))
    shutil.rmtree(folder, ignore_errors=True)
    return {"sample_id": sid, "subtype": found.get("subtype", ""),
            "ha_reference": segment_reference(found, "HA"),
            "na_reference": segment_reference(found, "NA"),
            "state": found.get("state", "failed")}


def name_samples(summary_dir: str, flucut: str, references: str,
                 chosen: str, workdir: str, jobs: int, threads: int,
                 out: str) -> None:
    samples = pd.read_csv(f"{summary_dir}/samples.tsv", sep="\t", dtype=str,
                          keep_default_na=False)
    if chosen:
        samples = samples[samples.sample_id.isin(chosen.split(","))]
    version = flucut_version(flucut)
    references = os.path.expanduser(references)
    logger.info(f"{len(samples)} samples with {version} and the references "
                f"{references}")
    tasks = [(row.sample_id, row.reads_path, flucut, references, workdir,
              threads) for row in samples.itertuples()]
    with Pool(jobs) as pool:
        rows = []
        for found in pool.imap_unordered(name_sample, tasks):
            rows.append(found)
            logger.info(f"{found['sample_id']}: {found['subtype'] or '–'} "
                        f"({len(rows)} of {len(tasks)})")
    shutil.rmtree(workdir, ignore_errors=True)
    table = pd.DataFrame(rows).sort_values("sample_id")
    table["flucut_version"] = version
    table["reference_set"] = os.path.basename(references)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    table.to_csv(out, sep="\t", index=False)
    named = int((table.subtype != "").sum())
    logger.info(f"{named} of {len(table)} samples named, written to {out}")


if __name__ == "__main__":
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])
    name_samples(args["--summary"], args["--flucut"], args["--references"],
                 args["--samples"], args["--workdir"], int(args["--jobs"]),
                 int(args["--threads"]), args["--out"])
