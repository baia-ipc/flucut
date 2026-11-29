"""The subtype in the report: whether the one flucut assigned is the
one the mapping shows, with the evidence for HA and NA, the subtype
IRMA assembled, and the references of all segments."""

from amplicon_classifier.html import Markup, badge, card, chip, table
from amplicon_classifier.report_subtype import (mapping_cells,
                                                reference_text,
                                                subtype_note)
from amplicon_classifier.subtype import PARTS, part

from .subtype import STATUS

MARKS = {"same": "same", "different": "different",
         "unknown": "cannot be told"}


def subtype_badge(compared: dict | None) -> str:
    """The verdict on the subtype, as a state with its line."""
    if not compared:
        return ""
    return badge(STATUS[compared["status"]], compared["text"])


def subtype_chips(compared: dict | None) -> list[str]:
    """The subtype of the mapping and of each IRMA run."""
    if not compared:
        return []
    out = [chip(f"mapping: {compared['mapping'] or 'no subtype'}")]
    out += [chip(f"{label}: {found or 'no subtype'}")
            for label, found in compared["irma"].items()]
    return out


def _line(row: dict, said: dict, measured: dict, compared: dict) -> list:
    """The line of a segment: by the mapping, by flucut and, for HA and
    NA, by IRMA. HA and NA are judged; the references of the other
    segments are information."""
    gene = row["gene"]
    flucut_ref = reference_text(said["flucut_reference"],
                                said["flucut_reference_subtype"])
    if gene in PARTS:
        entry = compared["genes"][gene]
        return ([(gene, "hi"),
                 Markup(badge(STATUS[entry["status"]],
                              MARKS[entry["status"]]))]
                + mapping_cells(row, measured["genes"][gene])
                + [(entry["flucut"], "hi"), flucut_ref]
                + [(part(found, PARTS[gene]), "hi")
                   for found in compared["irma"].values()])
    same = said["same_reference"]
    mark = "" if same is None else Markup(
        badge("ok", "same reference") if same
        else badge("na", "other reference"))
    return ([gene, mark] + mapping_cells(row, None) + [None, flucut_ref]
            + [None] * len(compared["irma"]))


def subtype_card(s: dict, verdict: bool = True) -> str:
    """The subtype by segment: HA and NA with their evidence, then the
    references of the other segments; `verdict`: with the line of the
    verdict above the table."""
    measured, compared = s.get("subtype"), s.get("predictions_subtype")
    if not measured or not compared:
        return ""
    said = {row["gene"]: row for row in compared["segments"]}
    rows = sorted(measured["segments"], key=lambda r: r["gene"] not in PARTS)
    lines = [_line(row, said[row["gene"]], measured, compared)
             for row in rows]
    labels = list(compared["irma"])
    groups = [("", 2), ("mapping", 4), ("flucut", 2)]
    if labels:
        groups.append(("IRMA", len(labels)))
    return card(
        "Subtype",
        f'<p class="chips">{subtype_badge(compared)}</p>' if verdict else "",
        table(["segment", "", "type", "reference", "reads", "other type",
               "type", "reference"] + labels, lines, left=2, groups=groups),
        subtype_note(measured))
