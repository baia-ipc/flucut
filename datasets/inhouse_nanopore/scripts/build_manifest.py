#!/usr/bin/env python3
"""
Build the sample manifest from the GAKA sample sheet: one row per
isolate, run and barcode, with the location of its reads.

Usage:
    build_manifest.py [options] <sheet> <manifest> <skipped>

Arguments:
    <sheet>     Sample sheet (xlsx, sheet "Sheet1").
    <manifest>  Output: the manifest (TSV).
    <skipped>   Output: the rows not analysed, with the reason (TSV).

Options:
    --raw <dir>        Raw data folder
                       [default: /storage/virology/flu_sequencing/raw_data].
    --analysis <dir>   Analysis folder of the virology group (Porechop
                       per-barcode reads of runs not demultiplexed on the
                       instrument)
                       [default: /storage/virology/flu_sequencing/analysis].
    --old <file>       TSV of the samples of the earlier analysis, with
                       the paths of their IRMA runs
                       [default: sample_sheet/old_analysis.tsv].
    -h --help          Show this help message and exit.
    -V --version       Show the script version and exit.
    -v --verbose       Enable verbose logging.
    -q --quiet         Suppress log output.
"""

import os
import sys

import pandas as pd
from docopt import docopt
from loguru import logger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_locations import (RunKey, demultiplexed_on_instrument,  # noqa
                            index_folders, key_matches, minknow_barcode_dirs,
                            porechop_files, run_key)
from sheet_cells import split_cells  # noqa: E402
from isolate_evidence import evidence, strain_code  # noqa: E402
from sample_selection import select_samples  # noqa: E402

VERSION = "1.0"
ROLES = {"K": "artefact", "I": "control"}


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


class Locator:
    """Resolves run names and finds the reads of a barcode."""

    def __init__(self, raw: str, analysis: str):
        self.raw, self.analysis = raw, analysis
        self.raw_index = index_folders(raw)
        self.analysis_index = index_folders(analysis)
        self._demux: dict[RunKey, bool] = {}

    def groups(self, sheet: RunKey, max_days: int) -> dict:
        """Raw data folders matching a sheet key, grouped by run."""
        out: dict[RunKey, list[str]] = {}
        for name, key in self.raw_index.items():
            if key_matches(sheet, key, max_days):
                out.setdefault(key, []).append(name)
        return out

    def run_dir(self, folders: list[str]) -> str:
        """The folder of the run itself, before any processing."""
        plain = [f for f in folders if run_key(f) is not None and
                 not any(w in f.lower() for w in ("porechop", "irma",
                                                  "output"))]
        return (plain or folders)[0]

    def _analysis_tiers(self, key: RunKey) -> list[list[str]]:
        """Analysis folders of a run: those with the same tags first,
        then those whose tags are compatible (dates within 31 days)."""
        same, compatible = [], []
        for name, k in self.analysis_index.items():
            path = os.path.join(self.analysis, name)
            if k.tags == key.tags and key_matches(key, k, 31):
                same.append(path)
            elif key_matches(key, k, 31) or key_matches(k, key, 31):
                compatible.append(path)
        return [same, compatible]

    def analysis_folders(self, key: RunKey) -> list[str]:
        return [p for tier in self._analysis_tiers(key) for p in tier]

    def reads(self, key: RunKey, folders: list[str], barcode: int
              ) -> tuple[str, str, list[str]]:
        """(source, path, notes) of the reads of a barcode of a run;
        source is empty when none are found."""
        notes = []
        paths = [os.path.join(self.raw, f) for f in folders]
        if key not in self._demux:
            self._demux[key] = any(demultiplexed_on_instrument(p)
                                   for p in paths)
        if self._demux[key]:
            dirs = [d for p in paths for d in
                    minknow_barcode_dirs(p, barcode)]
            if len(dirs) > 1:
                notes.append(f"{len(dirs)} fastq_pass/barcode folders, "
                             f"first used")
            return ("minknow_fastq_pass", dirs[0], notes) if dirs else \
                ("", "", ["run demultiplexed on the instrument, but no "
                          f"fastq_pass/barcode{barcode:02d}"])
        tiers = [paths] + self._analysis_tiers(key)
        for tier in tiers:
            files = [f for p in tier for f in porechop_files(p, barcode)]
            if files:
                sizes = {os.path.getsize(f) for f in files}
                if len(sizes) > 1:
                    notes.append(f"{len(files)} different Porechop files "
                                 f"for this barcode, first used")
                return "porechop", files[0], notes
        return "", "", ["run not demultiplexed on the instrument and no "
                        f"Porechop file for barcode {barcode}"]


def candidate_runs(locator: Locator, key: RunKey) -> dict:
    """Runs the sheet name may mean, each with how it matches: 'exact'
    (date, number and tags), 'nearby date' (same number and tags, date
    within 31 days) or 'same date' (same date and tags, other number)."""
    out = {k: ("exact", f) for k, f in locator.groups(key, 0).items()}
    for k, f in locator.groups(key, 31).items():
        out.setdefault(k, ("nearby date", f))
    if len(key.date) == 8:
        for name, k in locator.raw_index.items():
            if k.date == key.date and k.number != key.number and \
                    key_matches(RunKey(key.date, k.number, key.tags), k):
                out.setdefault(k, ("same date", []))[1].append(name)
    return out


def r10_of_pair(keys: list, found: dict) -> RunKey | None:
    """Of exactly-named runs that differ only by flow cell (R9 or R10:
    one library sequenced twice), the R10 one; None otherwise."""
    exact = [k for k in keys if found[k][0] == "exact"]
    flowcell = {"r9", "r10"}
    rest = {k.tags - flowcell for k in exact}
    r10 = [k for k in exact if "r10" in k.tags]
    if len(exact) == 2 and len(rest) == 1 and len(r10) == 1 and \
            len({k.date for k in exact}) == 1:
        return r10[0]
    return None


def choose_run(found: dict) -> tuple[RunKey | None, str]:
    """The run chosen among candidates with reads (key: (match, folders,
    source, path, notes, evidence)), and why; None if undecided."""
    def having(test):
        return [k for k, v in found.items() if test(v)]
    for label, test in [
            ("the lab's analysis names this isolate with this barcode",
             lambda v: v[5] == "barcode"),
            ("exact name match", lambda v: v[0] == "exact"),
            ("the lab's analysis names this isolate",
             lambda v: v[5] == "name")]:
        keys = having(test)
        if len(keys) == 1:
            return keys[0], label
        if len(keys) > 1:
            r10 = r10_of_pair(keys, found)
            if r10 is not None:
                return r10, (f"{label}; the same library on an R9 and an "
                             f"R10 flow cell, R10 used")
            return None, f"several runs fit ({label})"
    if len(found) == 1:
        return next(iter(found)), "only run with reads of this barcode"
    return None, "several runs fit and nothing tells them apart"


def analysis_only(locator: Locator, run: str, key: RunKey, barcode: int
                  ) -> dict:
    """A run without a folder in raw_data: the Porechop file of the
    barcode in an analysis folder of the same date, number and tags."""
    for name, k in locator.analysis_index.items():
        if not key_matches(key, k, 0):
            continue
        files = porechop_files(os.path.join(locator.analysis, name), barcode)
        if files:
            return {"run_dir": name, "reads_source": "porechop",
                    "reads_path": files[0], "evidence": "", "match": "exact",
                    "notes": [f"no folder of '{run}' in raw_data; reads "
                              f"from the analysis folder {name}"]}
    return {"error": f"no run folder matches '{run}'"}


def resolve(locator: Locator, run: str, isolate: str, barcode: int
            ) -> dict:
    """Run folder and reads of one barcode named in the sheet."""
    key = run_key(run)
    if key is None:
        return {"error": f"run name '{run}' not understood"}
    candidates = candidate_runs(locator, key)
    if not any(m != "same date" for m, _ in candidates.values()):
        return analysis_only(locator, run, key, barcode)
    code = strain_code(isolate)
    found, missing = {}, []
    for gkey, (match, folders) in candidates.items():
        source, path, why = locator.reads(gkey, folders, barcode)
        if not source:
            missing.extend(why)
            continue
        places = [os.path.join(locator.raw, f) for f in folders] + \
            locator.analysis_folders(gkey)
        found[gkey] = (match, folders, source, path, why,
                       evidence(places, code, barcode))
    if not found:
        return {"error": "; ".join(dict.fromkeys(missing))}
    chosen, reason = choose_run(found)
    names = ", ".join(f"{locator.run_dir(v[1])} ({v[0]}"
                      f"{', named in lab analysis' if v[5] else ''})"
                      for v in found.values())
    if chosen is None:
        return {"error": f"'{run}' is ambiguous: {reason}: {names}"}
    match, folders, source, path, why, seen = found[chosen]
    run_dir = locator.run_dir(folders)
    notes = []
    if len(found) > 1:
        notes.append(f"'{run}' could be {names}; chosen {run_dir}: "
                     f"{reason}")
    elif match != "exact":
        notes.append(f"'{run}' resolved to {run_dir} ({match}"
                     f"{', confirmed by the lab analysis' if seen else ''})")
    elif run_dir != run:
        notes.append(f"run '{run}' resolved to folder {run_dir}")
    return {"run_dir": run_dir, "reads_source": source,
            "reads_path": path, "notes": notes + why,
            "evidence": seen, "match": match}


def sheet_rows(sheet: str) -> pd.DataFrame:
    table = pd.read_excel(sheet, sheet_name="Sheet1", dtype=str)
    table.insert(0, "sheet_row", table.index + 2)   # row number in Excel
    return table


def build_manifest(sheet: str, manifest: str, skipped: str, raw: str,
                   analysis: str, old: str) -> None:
    table = sheet_rows(sheet)
    locator = Locator(raw, analysis)
    old_table = pd.read_csv(old, sep="\t", dtype=str).fillna("")
    old_by_id = old_table.set_index("sample_id").to_dict("index")
    rows, skips = [], []
    for _, r in table.iterrows():
        base = {"sheet_row": r.sheet_row, "isolate": r.isolate_name,
                "sheet_aa": r.wrong_AA_is_K}
        if pd.isna(r.GridION_run) or pd.isna(r.Barcode):
            skips.append(base | {"run_sheet": r.GridION_run,
                                 "barcode_sheet": r.Barcode,
                                 "reason": "no run or barcode in the sheet"})
            continue
        if r.wrong_AA_is_K not in ROLES:
            skips.append(base | {"run_sheet": r.GridION_run,
                                 "barcode_sheet": r.Barcode,
                                 "reason": "no amino acid call (K or I)"})
            continue
        pairs, cell_notes = split_cells(r.Barcode, r.GridION_run)
        if not pairs:
            skips.append(base | {"run_sheet": r.GridION_run,
                                 "barcode_sheet": r.Barcode,
                                 "reason": "; ".join(cell_notes)})
            continue
        extra = [] if pd.isna(r.iloc[-1]) else \
            [f"sheet comment '{r.iloc[-1]}'"]
        for pair in pairs:
            entry = base | {"run_sheet": pair.run,
                            "barcode_sheet": r.Barcode}
            if pair.barcode is None:
                skips.append(entry | {"reason": "; ".join(pair.notes)})
                continue
            found = resolve(locator, pair.run, r.isolate_name, pair.barcode)
            if "error" in found:
                skips.append(entry | {"reason": found["error"],
                                      "run_dir": found.get("run_dir", "")})
                continue
            barcode = f"barcode{pair.barcode:02d}"
            sample_id = f"{found['run_dir']}/{barcode}"
            old_row = old_by_id.get(sample_id, {})
            rows.append(entry | {
                "sample_id": sample_id,
                "expected_aa": "I",
                "role": ROLES[r.wrong_AA_is_K],
                "host": "" if pd.isna(r.Host) else r.Host,
                "run_dir": found["run_dir"], "barcode": barcode,
                "reads_source": found["reads_source"],
                "reads_path": found["reads_path"],
                "run_match": found["match"],
                "lab_analysis_names_isolate": found["evidence"] or "no",
                "in_old_analysis": "yes" if old_row else "no",
                "baseline_irma_path": old_row.get("baseline_irma_path", ""),
                "notes": "; ".join(cell_notes + pair.notes + extra +
                                   found["notes"])})
    write_outputs(rows, skips, manifest, skipped)


def write_outputs(rows: list, skips: list, manifest: str, skipped: str
                  ) -> None:
    out = pd.DataFrame(rows)
    before = len(out)
    out = out.drop_duplicates(subset=["isolate", "sample_id"])
    if before > len(out):
        logger.warning(f"{before - len(out)} duplicated isolate rows of "
                       f"the same run and barcode removed")
    shared = out.groupby("sample_id")["isolate"].transform("count")
    roles = out.groupby("sample_id")["role"].transform("nunique")
    out.loc[shared > 1, "notes"] = out.loc[shared > 1, "notes"].map(
        lambda n: "; ".join(x for x in [n, "reads shared with another "
                                        "isolate of the sheet"] if x))
    out.loc[roles > 1, "notes"] += "; isolates of this barcode disagree " \
                                   "on the role (K and I)"
    out = select_samples(out)
    columns = ["sample_id", "isolate", "expected_aa", "sheet_aa", "role",
               "selected", "selection", "host", "run_dir", "barcode",
               "reads_source", "reads_path", "run_match",
               "lab_analysis_names_isolate", "in_old_analysis",
               "baseline_irma_path", "run_sheet",
               "barcode_sheet", "sheet_row", "notes"]
    out[columns].sort_values(["run_dir", "barcode"]).to_csv(
        manifest, sep="\t", index=False)
    skip = pd.DataFrame(skips)
    skip.reindex(columns=["sheet_row", "isolate", "sheet_aa", "run_sheet",
                          "barcode_sheet", "run_dir", "reason"]).to_csv(
        skipped, sep="\t", index=False)
    chosen = out[out.selected == "yes"].sample_id.nunique()
    logger.info(f"{len(out)} manifest rows, {out.sample_id.nunique()} "
                f"samples ({chosen} selected), {len(skip)} rows skipped")


if __name__ == "__main__":
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])
    build_manifest(args["<sheet>"], args["<manifest>"], args["<skipped>"],
                   args["--raw"], args["--analysis"], args["--old"])
