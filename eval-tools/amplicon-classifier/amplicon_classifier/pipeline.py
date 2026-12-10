"""The run: map the reads to the references given, classify them in
parallel, write the results; with a directory of alignments, classify
from the alignments kept there, made first if needed (see
kept_alignments.py). The references are an input (see
reference_choice.py for their choice)."""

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

from .amplicons import Params
from .origins import COVER_CLASSES
from .analysis import init_worker, process_batch
from .kept_alignments import (complete_record, make_alignments,
                              open_alignments, reusable)
from .mapping import mapping_command, minimap2_running, read_groups
from .irma_config import read_parameters
from .offtarget import cluster_offtarget
from .primers import OLIGOS
from .reference_choice import read_choice
from .references import Reference, load_references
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
    min_deletion: int = 80
    # parts of a read cut at its deletions shorter than this are counted:
    # the minimum read length of the assembler, given or read from the
    # parameters of an IRMA run (irma_config); None: not asked
    min_part_length: int | None = None
    irma_config: str = ""
    irma_min_support: int | None = None   # MIN_CONS_SUPPORT of irma_config
    min_junction_reads: int = 20    # smallest cluster of deletions listed
    max_site_mismatches: int | None = 5   # None: list every site
    command: str = ""
    # a directory of kept alignments: read if they are those a mapping
    # would make, else made and kept there
    alignments: str = ""
    only_align: bool = False   # make the kept alignments, no classification


def _irma_parameters(config: Config) -> None:
    """Take the minimum read length (unless given) and the consensus
    support from the IRMA parameters of the configuration."""
    if not config.irma_config:
        return
    found = read_parameters(config.irma_config)
    if config.min_part_length is None:
        config.min_part_length = found["MIN_LEN"]
    config.irma_min_support = found.get("MIN_CONS_SUPPORT")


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


def _analyse(config: Config, references: list[Reference], params: Params,
             sam, rows_path: str) -> tuple[Counter, Coverage, list]:
    """Classify the reads of the SAM records `sam` (grouped by read),
    writing the per-read table to `rows_path`."""
    counts: Counter = Counter()
    measured = Coverage(references, COVER_CLASSES)
    offtarget: list = []
    workers = max(1, config.threads)
    slots = threading.Semaphore(4 * workers)
    with open(rows_path, "wb") as rows_file:
        gzip = subprocess.Popen(["gzip", "-c", "-3"], stdin=subprocess.PIPE,
                                stdout=rows_file, text=True)
        try:
            gzip.stdin.write(HEADER)
            with multiprocessing.Pool(workers, init_worker,
                                      (references, params)) as pool:
                results = pool.imap(process_batch, _batches(sam, slots))
                for result in results:
                    slots.release()
                    counts.update(result.counts)
                    measured.add(result.coverage)
                    offtarget.extend(result.offtarget[:OFFTARGET_PER_BATCH])
                    gzip.stdin.write("".join(result.rows))
                    if counts["reads"] % 200000 < BATCH_READS:
                        logger.info(f"{counts['reads']} reads analysed")
        finally:
            gzip.stdin.close()
            failed = gzip.wait() != 0
    if failed:
        raise RuntimeError(f"gzip failed writing {rows_path}")
    return counts, measured, offtarget


def _map_and_analyse(config: Config, references: list[Reference],
                     params: Params, rows_path: str
                     ) -> tuple[Counter, Coverage, list]:
    """Map the reads and classify them as minimap2 writes its records."""
    with tempfile.TemporaryDirectory() as tmp:
        ref_path = os.path.join(tmp, "references.fasta")
        write_fasta(ref_path, [(r.name, r.seq) for r in references])
        command = mapping_command(config.minimap2, ref_path, config.reads,
                                  config.threads)
        with minimap2_running(command) as mapper:
            out = _analyse(config, references, params, mapper.stdout,
                           rows_path)
    return out


def _from_kept(config: Config, references: list[Reference], params: Params,
               rows_path: str) -> tuple[Counter, Coverage, list]:
    """Classify the reads from the alignments kept in
    `config.alignments`."""
    with open_alignments(config.alignments) as sam:
        return _analyse(config, references, params, sam, rows_path)


def _references(config: Config) -> tuple[list[Reference], list[dict],
                                         dict]:
    """The references given, the evidence of their choice and the subtype
    each candidate of the choice names (from the record of the choice
    beside them, if any: see reference_choice.py)."""
    references = load_references(config.references)
    choice = read_choice(config.references) or {}
    adapted = {e["name"]: e["adapted_bases"]
               for e in choice.get("references", [])}
    for ref in references:
        ref.adapted = adapted.get(ref.name, 0)
    subtypes = {r.name: subtype_of(r.description) for r in references}
    subtypes.update(choice.get("subtypes", {}))
    logger.info("references: " + ", ".join(
        f"{r.gene} {r.name}" for r in references))
    return references, choice.get("reference_choice", []), subtypes


def align(config: Config) -> None:
    """Make the kept alignments of the reads in `config.alignments`,
    unless those there are still those a mapping would make."""
    if reusable(config.alignments, config.minimap2, config.reads,
                config.references):
        logger.info(f"alignments kept in {config.alignments} reused")
        complete_record(config.alignments, config.reads)
        return
    logger.info(f"mapping the reads into {config.alignments}")
    make_alignments(config.minimap2, config.references, config.reads,
                    config.alignments, config.threads)


def write_json(path: str, data: dict) -> None:
    """Write `data` as JSON, replacing `path` only once it is complete."""
    with open(path + ".tmp", "w") as handle:
        json.dump(data, handle)
    os.replace(path + ".tmp", path)


def run(config: Config) -> dict | None:
    """Classify the reads of one sample; returns the summary written.
    With `alignments`, the reads are classified from the alignments kept
    there, made first if missing or out of date; with `only_align`, only
    the alignments are made."""
    references, evidence, subtypes = _references(config)
    if config.alignments:
        align(config)
        if config.only_align:
            return None
    os.makedirs(config.outdir, exist_ok=True)
    _irma_parameters(config)
    params = Params(OLIGOS, min_deletion=config.min_deletion,
                    min_part=config.min_part_length)
    rows_path = os.path.join(config.outdir, READS)
    write_fasta(os.path.join(config.outdir, REFERENCES),
                [(f"{r.name} {r.description}", r.seq) for r in references])
    if config.alignments:
        logger.info("classifying the reads from the kept alignments")
        counts, measured, offtarget = _from_kept(config, references, params,
                                                 rows_path)
    else:
        logger.info("mapping and classifying the reads")
        counts, measured, offtarget = _map_and_analyse(
            config, references, params, rows_path)
    clusters = cluster_offtarget(offtarget)
    if clusters:
        write_fasta(os.path.join(config.outdir, "offtarget_amplicons.fasta"),
                    [(f"offtarget_{i} sampled_reads={c['sampled_reads']} "
                      f"template_length={c['template_length']}",
                      c["representative"])
                     for i, c in enumerate(clusters, 1)])
    summary = build_summary(
        config, params, references, evidence, counts, measured, clusters,
        subtypes)
    write_json(os.path.join(config.outdir, SUMMARY), summary)
    write_report(summary, os.path.join(config.outdir, REPORT))
    logger.info(f"results written to {config.outdir}")
    return summary
