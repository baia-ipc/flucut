"""Whether the lab's own analysis of a run names an isolate.

Used to tell apart runs that the sample sheet names ambiguously. The
analysis folder of a run holds file and folder names such as
"i6K241D1C_BC33" or "h2T241C8T_BC29.fasta", metadata tables
("SampleID,Barcode" lines) and FASTA files with the consensus of each
isolate. The strain code of an isolate ("j10K241D10T" in
"A/duck/Cambodia/j10K241D10T/2025") is looked up in all of these.
"""

import os
import re
from functools import lru_cache

_MAX_FASTA = 50_000_000      # bytes: larger FASTA files are not read


def strain_code(isolate_name: str) -> str:
    """Strain code of a GISAID-style isolate name, or ''."""
    for field in isolate_name.split("|"):
        parts = field.split("/")
        if len(parts) >= 4 and parts[0].strip().upper().startswith("A"):
            return parts[3].strip()
    return ""


@lru_cache(maxsize=None)
def folder_text(folder: str) -> tuple[str, ...]:
    """Lines naming samples in an analysis folder: file and folder
    names (to depth 3), lines of CSV files and FASTA headers."""
    lines: list[str] = []
    base = folder.rstrip(os.sep).count(os.sep)
    for path, dirs, files in os.walk(folder):
        if path.count(os.sep) - base >= 3:
            dirs[:] = []
        lines.extend(dirs)
        lines.extend(files)
        for name in files:
            full = os.path.join(path, name)
            try:
                if name.lower().endswith(".csv"):
                    with open(full, errors="replace") as handle:
                        lines.extend(handle.read().splitlines())
                elif name.lower().endswith((".fasta", ".fa")) and \
                        os.path.getsize(full) < _MAX_FASTA:
                    with open(full, errors="replace") as handle:
                        lines.extend(l[1:].strip() for l in handle
                                     if l.startswith(">"))
            except OSError:
                continue
    return tuple(lines)


def evidence(folders: list[str], code: str, barcode: int) -> str:
    """'barcode' if the strain code is named with this barcode in one of
    the folders, 'name' if only the strain code is named, '' if not."""
    if not code:
        return ""
    code_re = re.compile(rf"(?<![A-Za-z0-9]){re.escape(code)}"
                         rf"(?![A-Za-z0-9])", re.I)
    bc_re = re.compile(rf"(BC|NB|barcode)0*{barcode}(?!\d)", re.I)
    found = ""
    for folder in folders:
        for line in folder_text(folder):
            if code_re.search(line):
                if bc_re.search(line):
                    return "barcode"
                found = "name"
    return found
