"""The run: choose and adapt the references, map the reads, classify
them in parallel, write the results."""

import json
import multiprocessing
import os
import subprocess
import tempfile
import threading
from collections import Counter
from dataclasses import dataclass

import numpy as np
from loguru import logger

from .amplicons import CATEGORIES, Params
from .analysis import init_worker, process_batch
from .mapping import read_groups, start_minimap2
from .offtarget import cluster_offtarget
from .primers import OLIGOS
from .references import (Reference, adapt_references, choose_references,
                         load_references)
from .report import write_report
from .seqio import write_fasta
from .subtype import subtype_of
from .summary import build_summary
from .table import HEADER

BATCH_READS = 2000
OFFTARGET_PER_BATCH = 100
SUMMARY = "classifier_summary.json"
REPORT = "classifier_report.html"
READS = "reads.tsv.gz"
REFERENCES = "references.fasta"


@dataclass
class Config:
    reads: list[str]
    outdir: str
    name: str
    references: str
    threads: int = 8
    minimap2: str = "minimap2"
    error_rate: float = 0.2
    terminal_window: int = 10
    min_deletion: int = 80
    max_site_mismatches: int | None = 5   # None: list every site
    max_site_mismatches: int | None = 5   # None: list every site
    command: str = ""


class Coverage:
    """Depth along each reference by category, from intervals."""

    def __init__(self, references: list[Reference], categories: list[str]):
        self.categories = {c: i for i, c in enumerate(categories)}
        self.diff = [np.zeros((len(categories), r.length + 1), np.int64)
                     for r in references]
        self.used = False

    def add(self, intervals: list[tuple[int, str, int, int]]) -> None:
        for ref, category, start, end in intervals:
            diff = self.diff[ref]
            size = diff.shape[1] - 1
            start, end = max(start, 0), min(end, size)
            if start < end:
                row = self.categories[category]
                diff[row, start] += 1
                diff[row, end] -= 1
                self.used = True

    def depth(self, ref: int) -> np.ndarray:
        return np.cumsum(self.diff[ref], axis=1)[:, :-1]


def _batches(sam, slots: threading.Semaphore):
    """Batches of reads; waits for a free slot, so that the mapper does
    not run ahead of the analysis."""
    batch = []
    for name, lines in read_groups(sam):
        batch.append((name, lines))
        if len(batch) >= BATCH_READS:
            slots.acquire()
            yield batch
            batch = []
    if batch:
        slots.acquire()
        yield batch


def _map_and_analyse(config: Config, references: list[Reference],
                     params: Params, rows_path: str
                     ) -> tuple[Counter, Coverage, list]:
    counts: Counter = Counter()
    measured = Coverage(references, CATEGORIES)
    offtarget: list = []
    workers = max(1, config.threads)
    slots = threading.Semaphore(4 * workers)
    with tempfile.TemporaryDirectory() as tmp:
        ref_path = os.path.join(tmp, "references.fasta")
        write_fasta(ref_path, [(r.name, r.seq) for r in references])
        mapper = start_minimap2(config.minimap2, ref_path, config.reads,
                                config.threads)
        gzip = subprocess.Popen(["gzip", "-c", "-3"], stdin=subprocess.PIPE,
                                stdout=open(rows_path, "wb"), text=True)
        gzip.stdin.write(HEADER)
        with multiprocessing.Pool(workers, init_worker,
                                  (references, params)) as pool:
            results = pool.imap(process_batch,
                                _batches(mapper.stdout, slots))
            for result in results:
                slots.release()
                counts.update(result.counts)
                measured.add(result.coverage)
                offtarget.extend(result.offtarget[:OFFTARGET_PER_BATCH])
                gzip.stdin.write("".join(result.rows))
                if counts["reads"] % 200000 < BATCH_READS:
                    logger.info(f"{counts['reads']} reads analysed")
        gzip.stdin.close()
        gzip.wait()
        if mapper.wait() != 0:
            raise RuntimeError("minimap2 failed")
    return counts, measured, offtarget


def write_json(path: str, data: dict) -> None:
    """Write `data` as JSON, replacing `path` only once it is complete."""
    with open(path + ".tmp", "w") as handle:
        json.dump(data, handle)
    os.replace(path + ".tmp", path)


def run(config: Config) -> dict:
    """Classify the reads of one sample; returns the summary written."""
    os.makedirs(config.outdir, exist_ok=True)
    params = Params(OLIGOS, config.error_rate,
                    config.terminal_window,
                    min_deletion=config.min_deletion)
    all_refs = load_references(config.references)
    logger.info("choosing the reference of each segment")
    references, evidence = choose_references(
        all_refs, config.reads, config.minimap2, config.threads)
    references = adapt_references(references, config.reads,
                                  config.minimap2, config.threads)
    logger.info("references: " + ", ".join(
        f"{r.gene} {r.name}" for r in references))
    write_fasta(os.path.join(config.outdir, REFERENCES),
                [(f"{r.name} {r.description}", r.seq) for r in references])

    logger.info("mapping and classifying the reads")
    counts, measured, offtarget = _map_and_analyse(
        config, references, params, os.path.join(config.outdir, READS))
    clusters = cluster_offtarget(offtarget)
    if clusters:
        write_fasta(os.path.join(config.outdir, "offtarget_amplicons.fasta"),
                    [(f"offtarget_{i} sampled_reads={c['sampled_reads']} "
                      f"template_length={c['template_length']}",
                      c["representative"])
                     for i, c in enumerate(clusters, 1)])
    summary = build_summary(
        config, params, references, evidence, counts, measured, clusters,
        {r.name: subtype_of(r.description) for r in all_refs})
    write_json(os.path.join(config.outdir, SUMMARY), summary)
    write_report(summary, os.path.join(config.outdir, REPORT))
    logger.info(f"results written to {config.outdir}")
    return summary
