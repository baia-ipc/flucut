"""The subtype in the report: the type of HA and NA by the mapping, with
the reads behind it, and the references of all segments."""

from .html import card, note, table
from .subtype import PARTS


def reference_text(name: str | None, named: str | None) -> str | None:
    """A reference with the subtype its strain names."""
    if name is None:
        return None
    return f"{name} ({named})" if named else name


def mapping_cells(row: dict, entry: dict | None) -> list:
    """The cells of a segment by the mapping: the type (HA, NA), the
    reference, the reads behind the type and the next type."""
    reference = reference_text(row["reference"], row["reference_subtype"])
    if entry is None:
        return [None, reference, None, None]
    other = entry["other"]
    return [(entry["type"] or f"{entry['closest'] or '–'}?", "hi"),
            reference, entry["reads"],
            f"{other['type']}: {other['reads']:,}" if other else "none"]


def subtype_note(subtype: dict) -> str:
    return note(
        f"Reads: of the first {subtype['sampled_reads']:,} reads, those "
        f"which map to the references of that type; other type: the next "
        f"one. Under {subtype['min_reads']} reads on HA or NA the subtype "
        f"cannot be told. The references of the other segments (with the "
        f"subtype of their strain) are information.")


def subtype_card(s: dict) -> str:
    """The subtype by the mapping: HA and NA with their evidence, then
    the references of the other segments."""
    subtype = s.get("subtype")
    if not subtype:
        return ""
    rows = sorted(subtype["segments"], key=lambda r: r["gene"] not in PARTS)
    lines = [[(row["gene"], "hi")]
             + mapping_cells(row, subtype["genes"].get(row["gene"]))
             for row in rows]
    return card(
        f"Subtype: {subtype['measured'] or 'cannot be told'}",
        table(["segment", "type", "reference", "reads", "other type"],
              lines, left=2),
        subtype_note(subtype))
