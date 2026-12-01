#!/usr/bin/env python3
"""
Tabulate the real samples of the DIPScan paper: SRA run, subtype, the
manual curation of deletions per segment and DIPScan's published result.

Usage:
    tabulate_real_samples.py [options] <analysis_repo> <run_table>

Arguments:
    <analysis_repo>  Unpacked dipscan_analysis repository (it holds
                     real_data/data/manual_curation.xlsx and
                     real_data/data/selected_breakpoints.tsv).
    <run_table>      Run table of the BioProject (fetch_sra_run_table.sh).

Options:
    -s --segments=<file>  Also write one line per sample and segment.
    -h --help             Show this help message and exit.
    -V --version          Show the script version and exit.
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.

The sample table goes to standard output. The manual flags are read
from the free-text column "Why" of the curation workbook with the rules
of real_data/analysis.R of the repository: the text before the first
"[" is kept if it mentions a defective segment, and a segment is flagged
if its name occurs in that text. DIPScan flags a segment which has a
selected breakpoint; its DelVG share is the sum of estimated_dip_freq.
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import openpyxl
from docopt import docopt
from loguru import logger

VERSION = "1.0"
SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
SUBTYPES = {"H1N1": "A/H1N1pdm", "H3N2": "A/H3N2", "VIC": "B/Victoria"}
DEFECTIVE = re.compile(r"défectif|defectif|defective|DI", re.IGNORECASE)
CONTROL = re.compile(r"TEXT|TPCR")
STATUSES = {"ok", "rejected", "partial rejected"}


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def curation_text(why: str | None) -> str:
    """The part of the curator's remark which names defective segments."""
    text = (why or "").split("[")[0]
    if not DEFECTIVE.search(text):
        return ""
    if ";" in text:
        parts = [p for p in text.split(";") if DEFECTIVE.search(p)]
        text = parts[0] if parts else ""
    return text.strip()


def read_curation(workbook: Path) -> dict[str, dict]:
    """Curated samples of all sheets (one sheet per sequencing run)."""
    samples: dict[str, dict] = {}
    book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    for sheet in book:
        rows = sheet.iter_rows(values_only=True)
        header = next(rows)
        for row in rows:
            rec = dict(zip(header, row))
            if not rec.get("ID"):
                continue
            if str(rec["Status"]).lower() not in STATUSES:
                continue
            text = curation_text(rec["Why"])
            samples[rec["ID"]] = {
                "sequencing_run": sheet.title.split()[0],
                "reference": rec["Reference"],
                "curator": rec["Curateur"],
                "curation_status": rec["Status"],
                "manual_remark": text,
                "manual": {s for s in SEGMENTS if s in text},
            }
    return samples


def read_breakpoints(table: Path) -> dict[tuple[str, str], dict]:
    """DIPScan's selected breakpoints, summed per sample and segment."""
    found: dict[tuple[str, str], dict] = defaultdict(
        lambda: {"n": 0, "delvg": 0.0, "full": 1.0, "positions": []})
    with open(table, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if CONTROL.search(row["sample"]):
                continue
            entry = found[(row["sample"], row["Segment"].split("_")[-1])]
            entry["n"] += 1
            entry["delvg"] += float(row["estimated_dip_freq"])
            entry["full"] = min(entry["full"], float(row["estimated_fl_freq"]))
            entry["positions"].append(row["Positions"])
    return found


def read_runs(table: Path) -> dict[str, dict]:
    with open(table, newline="") as handle:
        return {r["sample_alias"]: r for r in csv.DictReader(
            handle, delimiter="\t")}


def comparison(manual: bool, entry: dict | None) -> str:
    """The five classes of Fig 7 of the paper."""
    if entry is None:
        return "manual only" if manual else "neither"
    if manual:
        return "both"
    return "DIPScan only, full-length < 50%" if entry["full"] < 0.5 \
        else "DIPScan only, full-length >= 50%"


def segment_rows(sample: str, cur: dict, found: dict) -> list[list]:
    rows = []
    for seg in SEGMENTS:
        entry = found.get((sample, seg))
        rows.append([
            sample, seg, int(seg in cur["manual"]),
            entry["n"] if entry else 0,
            f"{entry['delvg']:.3f}" if entry else "",
            f"{entry['full']:.3f}" if entry else "",
            ",".join(entry["positions"]) if entry else "",
            comparison(seg in cur["manual"], entry)])
    return rows


def sample_row(sample: str, cur: dict, run: dict | None, segs: list) -> list:
    shares = [float(r[4]) for r in segs if r[4]]
    sizes = [int(b) for b in run["fastq_bytes"].split(";")] if run else []
    control = bool(CONTROL.search(sample))
    return [
        sample, run["run_accession"] if run else "", cur["sequencing_run"],
        "control" if control else SUBTYPES.get(cur["reference"], "none"),
        cur["reference"], run["read_count"] if run else "", sum(sizes) or "",
        cur["curator"], cur["curation_status"],
        ",".join(r[1] for r in segs if r[2]),
        ",".join(r[1] for r in segs if r[3]),
        f"{max(shares):.3f}" if shares else "", cur["manual_remark"]]


def tabulate_real_samples(repo: Path, run_table: Path,
                          segments_file: Path | None) -> None:
    data = repo / "real_data" / "data"
    curation = read_curation(data / "manual_curation.xlsx")
    found = read_breakpoints(data / "selected_breakpoints.tsv")
    runs = read_runs(run_table)
    logger.info(f"{len(curation)} curated samples, {len(runs)} runs")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow([
        "sample", "run_accession", "sequencing_run", "subtype", "reference",
        "read_pairs", "fastq_bytes", "curator", "curation_status",
        "manual_defective_segments", "dipscan_defective_segments",
        "dipscan_max_delvg_share", "manual_remark"])
    all_segments = []
    for sample in sorted(curation):
        segs = segment_rows(sample, curation[sample], found)
        all_segments.extend(segs)
        out.writerow(sample_row(sample, curation[sample],
                                runs.get(sample), segs))
    if segments_file:
        with open(segments_file, "w", newline="") as handle:
            seg_out = csv.writer(handle, delimiter="\t", lineterminator="\n")
            seg_out.writerow([
                "sample", "segment", "manual_defective",
                "dipscan_breakpoints", "dipscan_delvg_share",
                "dipscan_full_length_share", "dipscan_deletions",
                "manual_vs_dipscan"])
            seg_out.writerows(all_segments)


if __name__ == "__main__":
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])
    tabulate_real_samples(
        Path(args["<analysis_repo>"]), Path(args["<run_table>"]),
        Path(args["--segments"]) if args["--segments"] else None)
