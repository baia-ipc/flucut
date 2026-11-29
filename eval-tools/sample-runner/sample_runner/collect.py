"""The per-sample outputs of a run collected into tables over the
samples, in <output-dir>/tables/:

  steps.tsv       one row per sample: whether each step is done
  site.tsv        the codon site of every IRMA run of every sample
                  (site_table.py), if the settings name a site
  consensus_*.tsv the whole-genome comparison (consensus_tables.py)

Every table is sorted before it is written, so two collections of the
same outputs give the same files.
"""

import os

import pandas as pd
from loguru import logger

from sample_runner import consensus_tables as ct
from sample_runner.settings import load_settings
from sample_runner.steps import Sample

CONSENSUS = [
    ("changes", ["pair", "sample_id", "segment", "pos_after",
                 "pos_before"]),
    ("segments", ["pair", "sample_id", "segment"]),
    ("markers", ["pair", "sample_id", "marker"]),
    ("marker_reads", ["sample_id", "run", "marker"])]


def write(df: pd.DataFrame, outdir: str, name: str, sort: list) -> None:
    """<outdir>/<name>.tsv, sorted by the given columns."""
    if len(df) and all(c in df.columns for c in sort):
        df = df.sort_values(sort, ignore_index=True, kind="stable")
    path = os.path.join(outdir, f"{name}.tsv")
    df.to_csv(path, sep="\t", index=False)
    logger.info(f"{len(df)} rows in {path}")


def step_table(samples: list[Sample]) -> pd.DataFrame:
    """yes/no for each step of each sample."""
    rows = []
    for sample in samples:
        row = {"sample": sample.sid}
        for step in sample.steps():
            if step.name != "raw_reads":
                row[step.name] = "yes" if step.done() else "no"
        rows.append(row)
    return pd.DataFrame(rows)


def site_table(samples: list[Sample], name: str) -> pd.DataFrame:
    frames = [pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
              for path in (os.path.join(s.base, "site", name)
                           for s in samples) if os.path.exists(path)]
    return pd.concat(frames, ignore_index=True) if frames \
        else pd.DataFrame()


def consensus_tables(outdir: str, results: str, sids: list[str]) -> None:
    tables = {name: ct.read_sample_tables(results, sids, name)
              for name, _ in CONSENSUS}
    if not len(tables["segments"]):
        logger.warning("no sample has been compared yet")
        return
    for name, sort in CONSENSUS:
        frame = tables[name]
        if name == "markers":
            frame = ct.mark_readable(frame)
        write(frame, outdir, f"consensus_{name}", sort)
    changes, segments = tables["changes"], tables["segments"]
    write(ct.by_sample(changes, segments, tables["markers"]), outdir,
          "consensus_by_sample", ["pair", "sample_id"])
    write(ct.by_segment(changes, segments), outdir,
          "consensus_by_segment", ["pair", "segment"])
    write(ct.marker_summary(tables["markers"]), outdir,
          "consensus_marker_summary", ["pair", "segment", "marker"])


def collect(dataset: str, results: str) -> None:
    """The tables of the samples of <dataset> processed in <results>."""
    settings = load_settings(dataset)
    samples = [Sample(r, settings, results)
               for r in settings.dataset.samples]
    outdir = os.path.join(results, "tables")
    os.makedirs(outdir, exist_ok=True)
    write(step_table(samples), outdir, "steps", ["sample"])
    if settings.site is not None:
        write(site_table(samples, settings.site.table_name), outdir,
              "site", ["sample_id", "label"])
    consensus_tables(outdir, results, [s.sid for s in samples])
