"""Parsing of the Barcode and GridION_run cells of the sample sheet.

A cell can name several barcodes or runs ("NB07 & NB37 (orginal), NB20
(isolates)", "BC26, BC27"), use BC or NB prefixes, carry the primer name
("MBTuni-12 NB80") or typos ("NEB13"). Each cell pair is turned into a
list of (barcode number, run name, notes).
"""

import re
from dataclasses import dataclass, field

_BARCODE = re.compile(r"(NEB|NB|BC|barcode)\s*0*(\d{1,2})\b", re.I)
_ANNOTATION = re.compile(r"\(([^)]*)\)")


@dataclass
class CellPair:
    """One barcode of one run, as read from a row of the sheet."""
    barcode: int | None
    run: str
    run_hint: str = ""          # text in brackets after the run name
    notes: list[str] = field(default_factory=list)


def _strip_annotation(token: str) -> tuple[str, str]:
    """Token without its bracketed annotation, and the annotation."""
    notes = "; ".join(m.strip() for m in _ANNOTATION.findall(token))
    return _ANNOTATION.sub("", token).strip(), notes


def parse_barcode(token: str) -> tuple[int | None, list[str]]:
    """Barcode number of a token such as "NB07", "BC26", "NEB13" or
    "MBTuni-12 NB80", with notes on anything unusual."""
    text, annotation = _strip_annotation(token)
    notes = [f"barcode annotated '{annotation}'"] if annotation else []
    match = _BARCODE.search(text)
    if match is None:
        return None, notes + [f"no barcode found in '{token.strip()}'"]
    prefix = match.group(1).upper()
    if prefix == "NEB":
        notes.append(f"barcode '{text}' read as NB{match.group(2)} (typo)")
    rest = (text[:match.start()] + text[match.end():]).strip()
    if rest:
        notes.append(f"barcode cell also says '{rest}'")
    return int(match.group(2)), notes


def _split(cell: str, separators: str) -> list[str]:
    return [t.strip() for t in re.split(separators, cell) if t.strip()]


def _pair_lists(barcodes: list[str], runs: list[str]) -> list | None:
    """Pairs of tokens: one each, or one run for all barcodes."""
    if len(barcodes) == len(runs):
        return list(zip(barcodes, runs))
    if len(runs) == 1:
        return [(b, runs[0]) for b in barcodes]
    return None


def split_cells(barcode_cell: str, run_cell: str) -> tuple[list, list]:
    """The (barcode, run) pairs named by the two cells of a row, and the
    notes about how they were split. Comma-separated groups are paired
    first (each group may hold "A & B"); otherwise all tokens are paired
    one to one, or the single run is used for every barcode."""
    notes = []
    b_groups = _split(barcode_cell, ",")
    r_groups = _split(run_cell, ",")
    pairs = None
    if len(b_groups) == len(r_groups):
        pairs = []
        for b_group, r_group in zip(b_groups, r_groups):
            sub = _pair_lists(_split(b_group, "&"), _split(r_group, "&"))
            if sub is None:
                pairs = None
                break
            pairs.extend(sub)
    if pairs is None:
        pairs = _pair_lists(_split(barcode_cell, "[,&]"),
                            _split(run_cell, "[,&]"))
    if pairs is None:
        return [], [f"cannot pair barcodes '{barcode_cell}' with runs "
                    f"'{run_cell}'"]
    if len(pairs) > 1:
        notes.append(f"cell split into {len(pairs)} run+barcode pairs")
    out = []
    for b_token, r_token in pairs:
        number, b_notes = parse_barcode(b_token)
        run, hint = _strip_annotation(r_token)
        out.append(CellPair(number, run, hint, b_notes))
    return out, notes
