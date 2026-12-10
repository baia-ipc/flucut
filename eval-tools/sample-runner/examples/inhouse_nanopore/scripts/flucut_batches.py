#!/usr/bin/env python3
"""
Run flucut once on the analysed barcodes of each sequencing run with at
least two of them, to get the combined report and dashboard of the run
(results/<run>/flucut_batch/). It uses the flucut of the reports
(flucut_reports in the settings), with the same settings as for each
sample. Only the reports are kept: the trimmed reads (the same as those
of each sample) are removed. A run whose batch is finished with that
flucut (its summary has the median depth of the 5' terminal reads) is not
run again.

Usage:
    flucut_batches.py [options]

Options:
    --runs <list>    Comma-separated run folders, instead of all.
    --parallel <n>   Runs processed at the same time [default: 2].
    --manifest <f>   Manifest
        [default: ../code/datasets/inhouse_nanopore/sample_sheet/manifest.tsv].
    --config <f>     Settings [default: workflow/config/config.yaml].
    --results <dir>  Results folder [default: results].
    -n --dry-run     Only list the runs and their inputs.
    -h --help        Show this help message and exit.
    -V --version     Show the script version and exit.
    -v --verbose     Enable verbose logging.
    -q --quiet       Suppress log output.
"""

import glob
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import yaml
from docopt import docopt
from loguru import logger

VERSION = "1.0"
MIN_BARCODES = 2


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def run_inputs(manifest: str) -> dict:
    """run folder -> read sources of its analysed barcodes (a barcode
    directory of fastq_pass, or a Porechop per-barcode file)."""
    m = pd.read_csv(manifest, sep="\t", dtype=str, keep_default_na=False)
    m = m[m.selected == "yes"].drop_duplicates("sample_id")
    runs = {}
    for run, part in m.groupby("run_dir"):
        if len(part) >= MIN_BARCODES:
            runs[run] = sorted(part.reads_path)
    return runs


# the member of a segment in a complete summary, in either spelling
# (see predictions_eval.flucut_names.STORED_NAMES)
DEPTH_KEYS = ("median_terminal_5p_depth", "median_full_depth")


def outdir(results: str, run: str) -> str:
    return os.path.join(results, run, "flucut_batch")


def finished(results: str, run: str) -> bool:
    try:
        with open(os.path.join(outdir(results, run),
                               "flucut_summary.json")) as handle:
            text = handle.read()
        # the per-segment depths are written when the summary is complete
        return json.loads(text).get("running") is False and any(
            key in text for key in DEPTH_KEYS)
    except (OSError, ValueError):
        return False


def run_batch(run: str, inputs: list, config: dict, results: str) -> bool:
    out = outdir(results, run)
    os.makedirs(out, exist_ok=True)
    log = os.path.join(results, "logs", run, "flucut_batch.log")
    os.makedirs(os.path.dirname(log), exist_ok=True)
    logger.info(f"{run}: flucut on {len(inputs)} barcodes started")
    with open(log, "w") as handle:
        code = subprocess.run(
            ["/usr/bin/time", "-v", config["flucut_reports"], "-j",
             str(config["threads"]["flucut"]), "-o", out, "-L",
             f"{out}/flucut.log"] + inputs,
            stdout=handle, stderr=subprocess.STDOUT).returncode
    if code != 0 or not finished(results, run):
        logger.error(f"{run}: flucut FAILED, see {log}")
        return False
    for reads in glob.glob(os.path.join(out, "*.fastq.gz")):
        os.remove(reads)
    logger.info(f"{run}: flucut done")
    return True


def main() -> None:
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])
    with open(args["--config"]) as handle:
        config = yaml.safe_load(handle)
    results = args["--results"]
    runs = run_inputs(args["--manifest"])
    if args["--runs"]:
        runs = {r: runs[r] for r in args["--runs"].split(",") if r in runs}
    todo = {r: i for r, i in runs.items() if not finished(results, r)}
    if args["--dry-run"]:
        for run, inputs in runs.items():
            state = "to do" if run in todo else "done"
            print(f"{run}\t{len(inputs)} barcodes\t{state}")
        print(f"{len(runs)} runs, {len(todo)} to do")
        return
    os.nice(19)    # the machines are shared: the lowest priority
    with ThreadPoolExecutor(max_workers=int(args["--parallel"])) as pool:
        ok = list(pool.map(lambda r: run_batch(r, todo[r], config,
                                               results), todo))
    logger.info(f"{sum(ok)} of {len(todo)} runs done")


if __name__ == "__main__":
    main()
