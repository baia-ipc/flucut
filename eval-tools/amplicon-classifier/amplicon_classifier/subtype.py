"""The subtype of a sample as the mapping shows it.

The mapping gives the H of the HA reference chosen for the sample and
the N of the NA reference chosen (references.choose_references()): the
subtype is read from the description of a reference, "(H5N1)". The
evidence is the number of sampled reads which map to the references of
each H and of each N. The subtype is told from HA and NA only; the
references of the other segments are listed as information."""

import re

from .references import GENES

MIN_READS = 20     # fewer sampled reads on HA or NA: the type is not told
PARTS = {"HA": "H", "NA": "N"}
_SUBTYPE = re.compile(r"\b(H\d+)(N\d+)\b")


def subtype_of(description: str) -> str | None:
    """The subtype named in the description of a reference."""
    found = _SUBTYPE.search(description or "")
    return found.group(1) + found.group(2) if found else None


def part(subtype: str | None, letter: str) -> str | None:
    """The H or the N (`letter`) of a subtype, e.g. "H5" of "H5N1"."""
    found = re.search(letter + r"\d+", subtype or "")
    return found.group(0) if found else None


def join(h: str | None, n: str | None) -> str | None:
    if h is None and n is None:
        return None
    return (h or "H?") + (n or "N?")


def _gene_evidence(gene: str, segment: int, evidence: list[dict],
                   subtypes: dict[str, str | None]) -> dict:
    """What the sampled reads say about the H (or the N): the reference
    chosen, the reads on the references of each type, and the type."""
    letter = PARTS[gene]
    entries = [e for e in evidence if e["segment"] == segment]
    chosen = next((e for e in entries if e["chosen"]), None)
    by_type: dict[str, int] = {}
    for e in entries:
        kind = part(subtypes.get(e["reference"]), letter) or "unknown"
        by_type[kind] = by_type.get(kind, 0) + e["sample_reads"]
    kind = part(subtypes.get(chosen["reference"]), letter) if chosen \
        else None
    reads = by_type.get(kind, 0) if kind else 0
    others = sorted(((n, k) for k, n in by_type.items() if k != kind),
                    reverse=True)
    return {"reference": chosen["reference"] if chosen else None,
            "type": kind if reads >= MIN_READS else None,
            "closest": kind, "reads": reads, "by_type": by_type,
            "other": {"type": others[0][1], "reads": others[0][0]}
            if others else None}


def subtype_summary(evidence: list[dict], subtypes: dict[str, str | None],
                    references: list[dict], sampled_reads: int) -> dict:
    """The subtype of a sample. `evidence`: of the choice of the
    references; `subtypes`: the subtype named by each reference of the
    set; `references`: those chosen (name, gene, segment)."""
    genes = {gene: _gene_evidence(gene, segment, evidence, subtypes)
             for segment, gene in GENES.items() if gene in PARTS}
    return {"measured": join(genes["HA"]["type"], genes["NA"]["type"]),
            "min_reads": MIN_READS, "sampled_reads": sampled_reads,
            "genes": genes,
            "segments": [{"gene": r["gene"], "segment": r.get("segment"),
                          "reference": r["name"],
                          "reference_subtype": subtypes.get(r["name"])}
                         for r in references],
            "reference_subtypes": {k: v for k, v in subtypes.items() if v}}
