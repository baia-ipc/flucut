"""What a changed consensus position does to the protein.

Residues are counted on the coding sequence of the reference
amplicon-classifier chose for that segment of that sample (its summary
names the reference and the file it comes from), not on an open reading
frame of the consensus itself: a consensus with a frameshift, which
Nanopore homopolymers produce, would otherwise give residue numbers that
drift after it. The consensus is aligned to the reference CDS as the HA
consensus is aligned in cds_alignment.py, and a position of the
consensus is read as the reference codon it is aligned to. The residue
numbers written are those of a fixed record of the numbering set
(numbering.py), so that a residue has the same number in every sample:
HA residues are counted on HA0 from the initiator methionine of that
record.

The protein of a segment is the longest reading frame of its reference:
PB2, PB1, PA, HA, NP, NA, M1, NS1. The smaller frames (PB1-F2, PA-X, M2,
NEP) are covered by the markers, which find their positions by an
anchor peptide.
"""

import json
import os

from Bio import SeqIO

from sample_runner import markers
from sample_runner.cds_alignment import map_positions, reference_cds
from sample_runner.markers import call_codon
from sample_runner.numbering import NumberingSet

PROTEIN = {"PB2": "PB2", "PB1": "PB1", "PA": "PA", "HA": "HA", "NP": "NP",
           "NA": "NA", "MP": "M1", "NS": "NS1"}


def chosen_references(classifier_summary: str
                      ) -> tuple[str, dict[int, str], dict[str, list]]:
    """(reference file, {segment: reference name}, {reference: internal
    priming sites}) of a sample, from the summary of amplicon-classifier.
    A site is one the mapping found: the reads primed there begin with
    the primer's bases rather than the template's."""
    with open(classifier_summary) as handle:
        summary = json.load(handle)
    path = summary.get("inputs", {}).get("references", "")
    names = {int(r["segment"]): r["name"] for r in summary.get(
        "references", []) if r.get("segment")}
    sites = {}
    for site in summary.get("internal_sites", []):
        sites.setdefault(site["reference"], []).append(site)
    return path, names, sites


def chosen_from_choice(fasta: str
                       ) -> tuple[str, dict[int, str], dict[str, list]]:
    """(reference file, {segment: reference name}, {}) of a sample from the
    references choose-references wrote and the record of the choice beside
    them (same name, .json). For a sample the classifier does not handle
    (paired reads): there are no internal priming sites."""
    with open(os.path.splitext(fasta)[0] + ".json") as handle:
        record = json.load(handle)
    return fasta, {int(r["segment"]): r["name"]
                   for r in record["references"] if r.get("segment")}, {}


class Reference:
    """One segment's reference: the record the classifier chose, its
    coding sequence and the internal priming sites the mapping found in
    it."""

    def __init__(self, path: str, name: str, sites: list | None = None,
                 table: list[dict] | None = None,
                 numbering: NumberingSet | None = None):
        self.name = name
        self.seq = str(next(r.seq for r in SeqIO.parse(path, "fasta")
                            if r.id == name)).upper()
        self.cds = reference_cds(path, name)
        self.cds_start = self.seq.find(self.cds)
        # residue of the CDS -> its number on the record of the numbering
        # set (without a set: the residue itself)
        self.numbered_on, self.numbers = numbering.number(self.cds) \
            if numbering is not None else (name, {})
        self.sites = sites or []
        # where each marker of this segment lies in the reference, as
        # flucut places it (markers.py)
        self.anchored = {}
        for marker in table or []:
            self.anchored[marker["marker"]] = markers.anchor_in(marker,
                                                                self.seq)

    def positions(self, consensus: str) -> dict[int, int]:
        """0-based reference position -> 0-based consensus position."""
        return {int(r): int(c) for r, c in
                map_positions(consensus, self.seq).items()}

    def codons(self, pos: dict[int, int]) -> dict[int, list[int]]:
        """Residue number (1-based, on the reference) -> the 0-based
        positions of the consensus aligned to its three bases; residues
        whose codon is not fully aligned are left out."""
        out = {}
        if self.cds_start < 0:
            return out
        for r in range(len(self.cds) // 3):
            got = [pos.get(self.cds_start + 3 * r + i) for i in range(3)]
            if all(p is not None for p in got):
                out[r + 1] = got
        return out

    def number(self, residue: int) -> str:
        """The number written for a residue of the CDS ("" before the
        first residue the numbering record has)."""
        if not self.numbers:
            return str(residue)
        return self.numbers.get(residue, "")

    def site_at(self, consensus_positions: dict[int, int],
                pos: int | None) -> dict:
        """The internal priming site nearest to the 1-based consensus
        position, if the position lies in it or within SITE_WINDOW bases
        of it."""
        out = {"internal_site": "", "site_distance": "", "site_reads": "",
               "site_mismatches": ""}
        if pos is None or not self.sites:
            return out
        on_consensus = {c: r for r, c in consensus_positions.items()}
        here = on_consensus.get(pos - 1)
        if here is None:
            return out
        here += 1       # 1-based on the reference, as flucut reports
        best = None
        for site in self.sites:
            lo, hi = site.get("from", site["position"]), \
                site.get("to", site["position"])
            distance = 0 if lo <= here <= hi else \
                min(abs(here - lo), abs(here - hi))
            if best is None or distance < best[0]:
                best = (distance, site)
        distance, site = best
        if distance > SITE_WINDOW:
            return out
        return {"internal_site": f"{site['gene']}:{site['position']}",
                "site_distance": distance, "site_reads": site["reads"],
                "site_mismatches": site.get("mismatches", "")}


SITE_WINDOW = 15    # bases: a change this far from a site is at it


def load_references(path: str, names: dict[int, str],
                    sites: dict[str, list],
                    table: list[dict], numbering: NumberingSet | None = None
                    ) -> dict[int, Reference]:
    """The reference of each segment, with the priming sites the
    mapping found in it, the markers of that segment placed on it and
    its residues numbered on the numbering set, if given."""
    have = {record.id for record in SeqIO.parse(path, "fasta")} if path \
        else set()
    return {n: Reference(path, name, sites.get(name),
                         [m for m in table if int(m["segment"]) == n],
                         numbering)
            for n, name in names.items() if name in have}


def effect(codon_before: str, codon_after: str) -> str:
    """synonymous, missense, nonsense, ambiguous (one side has an
    ambiguous residue such as I/K), unreadable (an N or a gap)."""
    a, b = call_codon(codon_before), call_codon(codon_after)
    if "X" in (a, b):
        return "unreadable"
    if a == b:
        return "synonymous"
    if "/" in a or "/" in b:
        return "ambiguous"
    if "*" in (a, b):
        return "nonsense"
    return "missense"


def residue_at(codons: dict[int, list[int]], pos: int | None) -> int | None:
    """The residue whose codon holds the 1-based consensus position."""
    if pos is None:
        return None
    for residue, got in codons.items():
        if pos - 1 in got:
            return residue
    return None


def annotate(gene: str, residue: int | None, codons_a, codons_b,
             amended_a: dict, amended_b: dict,
             number: str | None = None) -> dict:
    """Protein, residue and codons of a change in a segment of the gene
    <gene> (PB2, ..., MP, NS), read at the same residue (of the reference
    CDS) of both consensus sequences; <number> is the residue number
    written (default: the residue itself)."""
    out = {"protein": PROTEIN[gene],
           "residue": (residue or "") if number is None else number,
           "codon_before": "", "codon_after": "", "aa_before": "",
           "aa_after": "", "effect": ""}
    if residue is None:
        return out | {"effect": "outside the aligned coding sequence"}
    before = "".join(amended_a.get(p + 1, "N")
                     for p in codons_a.get(residue, [])) or "---"
    after = "".join(amended_b.get(p + 1, "N")
                    for p in codons_b.get(residue, [])) or "---"
    return out | {"codon_before": before, "codon_after": after,
                  "aa_before": call_codon(before),
                  "aa_after": call_codon(after),
                  "effect": "indel" if "-" in before + after
                  else effect(before, after)}
