"""Finding a sequencing run and the reads of one barcode on the server.

Run names in the sample sheet do not always match the folder names
("Influenza_Run26", "Influenza-Run_47", "2025_Influenza_Run_18_R10").
A name is reduced to a key: date, run number and the remaining tags
(R10, 20fmol, P2solo, ...). Folders of the same run made by later
processing (suffixes _Porechop, _IRMA_output, ...) share the key of the
run.

Reads of a barcode are taken from the MinKNOW folder
fastq_pass/barcodeNN of the run when the run was demultiplexed on the
instrument, otherwise from the per-barcode files written by Porechop
(BCNN.fastq[.gz]) in raw_data or in the analysis folder of the run.
"""

import os
import re
from dataclasses import dataclass
from datetime import date

PROCESSING_WORDS = {"porechop", "irma", "output", "new", "done", "out"}
_RUN_NUMBER = re.compile(r"(?:re)?run[_\- ]?0*(\d+)", re.I)
_SKIP_DIRS = {"pod5", "fast5", "fast5_pass", "fast5_fail", "fastq_fail",
              "pod5_pass", "pod5_fail", "other_reports"}


@dataclass(frozen=True)
class RunKey:
    """What identifies a run: date (2 to 8 digits), number and tags."""
    date: str
    number: int
    tags: frozenset

    def day(self) -> date | None:
        if len(self.date) != 8:
            return None
        try:
            return date(int(self.date[:4]), int(self.date[4:6]),
                        int(self.date[6:]))
        except ValueError:
            return None


def run_key(name: str) -> RunKey | None:
    """Key of a run or folder name; None if it names no numbered run."""
    match = re.match(r"\s*(\d{4,8})[_\- ]*(.*)$", name)
    if match is None:
        return None
    stamp, rest = match.groups()
    number = _RUN_NUMBER.search(rest)
    if number is None:
        number = re.search(r"influenza[_\-]0*(\d+)", rest, re.I)
    if number is None:
        return None
    after = rest[number.end():]
    tags = {t.lower() for t in re.split(r"[_\- ]+", after) if t}
    return RunKey(stamp, int(number.group(1)),
                  frozenset(tags - PROCESSING_WORDS))


def _tag_matches(tag: str, tags: frozenset) -> bool:
    return any(tag == t or (min(len(tag), len(t)) >= 3 and
                            (t.startswith(tag) or tag.startswith(t)))
               for t in tags)


def key_matches(sheet: RunKey, folder: RunKey, max_days: int = 0) -> bool:
    """Whether a folder is the run named in the sheet: same number, the
    tags of the sheet among those of the folder, and the same date (a
    shortened date is a prefix; max_days > 0 accepts nearby dates)."""
    if sheet.number != folder.number:
        return False
    if not all(_tag_matches(t, folder.tags) for t in sheet.tags):
        return False
    if len(sheet.date) < 8:
        return folder.date.startswith(sheet.date)
    if sheet.date == folder.date:
        return True
    a, b = sheet.day(), folder.day()
    return max_days > 0 and a is not None and b is not None and \
        abs((a - b).days) <= max_days


def index_folders(root: str) -> dict[str, RunKey]:
    """Key of every run folder directly under root."""
    out = {}
    for name in sorted(os.listdir(root)):
        key = run_key(name)
        if key is not None and os.path.isdir(os.path.join(root, name)):
            out[name] = key
    return out


def _walk(top: str, depth: int):
    """os.walk limited to a depth, skipping signal and report folders."""
    base = top.rstrip(os.sep).count(os.sep)
    for path, dirs, files in os.walk(top, followlinks=True):
        dirs[:] = sorted(d for d in dirs if d not in _SKIP_DIRS)
        if path.count(os.sep) - base >= depth:
            dirs[:] = []
        yield path, dirs, files


def minknow_barcode_dirs(run_dir: str, barcode: int) -> list[str]:
    """fastq_pass/barcodeNN folders of a run holding FASTQ files."""
    want = f"barcode{barcode:02d}"
    out = []
    for path, dirs, _ in _walk(run_dir, 6):
        if os.path.basename(path) == "fastq_pass" and want in dirs:
            folder = os.path.join(path, want)
            if any(f.endswith((".fastq.gz", ".fastq", ".fq.gz"))
                   for f in os.listdir(folder)):
                out.append(folder)
    return out


def demultiplexed_on_instrument(run_dir: str) -> bool:
    """Whether the run has any fastq_pass/barcodeNN folder."""
    for path, dirs, _ in _walk(run_dir, 6):
        if os.path.basename(path) == "fastq_pass":
            return any(d.startswith("barcode") for d in dirs)
    return False


def porechop_files(folder: str, barcode: int) -> list[str]:
    """Per-barcode FASTQ files written by Porechop under a folder."""
    pattern = re.compile(rf"(BC|NB|barcode)0*{barcode}\.f(ast)?q(\.gz)?$",
                         re.I)
    out = []
    for path, _, files in _walk(folder, 2):
        out.extend(os.path.join(path, f) for f in sorted(files)
                   if pattern.match(f))
    return out


def fastq_files(folder: str) -> list[str]:
    """FASTQ files of a MinKNOW barcode folder, in the order of the
    batch number at the end of their names."""
    files = [f for f in os.listdir(folder)
             if f.endswith((".fastq.gz", ".fastq", ".fq.gz"))]

    def batch(name: str) -> tuple:
        number = re.search(r"_(\d+)\.f", name)
        return (int(number.group(1)) if number else -1, name)
    return [os.path.join(folder, f) for f in sorted(files, key=batch)]
