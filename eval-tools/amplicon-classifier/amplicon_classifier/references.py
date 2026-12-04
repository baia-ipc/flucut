"""The segment references: loading, conserved termini, and the maps of
positions between references of a segment.

The positions of the analysis are those of complete segment references
(with the untranslated regions), not of the IRMA consensus: the consensus
of IRMA starts and ends inside the segment, and can be the sequence of a
deleted genome. The references of a sample are an input: any complete
segment references, e.g. those chosen by choose-references
(reference_choice.py).
"""

import os
import re
import subprocess
import tempfile
from dataclasses import dataclass

import edlib
import numpy as np

from .flucut_classes import TERMINUS_MAX_ERRORS, TERMINUS_REGION
from .mapping import SENSITIVE
from .seqio import read_fasta, write_fasta

GENES = {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA", 7: "M",
         8: "NS"}
TERMINUS_12 = "AGCRAAAGCAGG"
TERMINUS_13_RC = "CCTTGTTTCTACT"
_EQUALITIES = [("R", "A"), ("R", "G")]



@dataclass
class Reference:
    """A segment reference. `t12` and `t13` are the numbers of bases of
    the conserved termini present at its start and at its end (0: the
    record begins after the terminus, as many database records do)."""
    name: str
    description: str
    seq: str
    segment: int | None
    t12: int = 0
    t13: int = 0
    adapted: int = 0     # bases replaced by those of the sample

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def gene(self) -> str:
        return GENES.get(self.segment, self.name)

    @property
    def first_template(self) -> int:
        """0-based position of the first base after the 12 nt terminus."""
        return self.t12

    @property
    def last_template(self) -> int:
        """0-based position of the last base before the 13 nt terminus."""
        return self.length - 1 - self.t13


def _terminus_bases(seq: str) -> tuple[int, int]:
    """The bases of the conserved termini at the two ends of a segment,
    searched as flucut searches them (see flucut_classes)."""
    t12 = t13 = 0
    hit = edlib.align(TERMINUS_12, seq[:TERMINUS_REGION], mode="HW",
                      task="locations", k=TERMINUS_MAX_ERRORS,
                      additionalEqualities=_EQUALITIES)
    if hit["editDistance"] >= 0:
        t12 = hit["locations"][0][1] + 1
    tail = seq[-TERMINUS_REGION:]
    hit = edlib.align(TERMINUS_13_RC, tail, mode="HW", task="locations",
                      k=TERMINUS_MAX_ERRORS)
    if hit["editDistance"] >= 0:
        t13 = len(tail) - hit["locations"][-1][0]
    return t12, t13


def load_references(path: str) -> list[Reference]:
    """The references of a FASTA file; the segment number is read from
    the description ("segment 4"), as flucut does. Of a set of both
    types, the influenza B records are left out (the reads are of
    influenza A)."""
    records = read_fasta(path)
    if any("Influenza A virus" in d for _, d, _ in records):
        records = [r for r in records if "Influenza B virus" not in r[1]]
    references = []
    for name, description, seq in records:
        match = re.search(r"segment (\d)", description)
        segment = int(match.group(1)) if match else None
        t12, t13 = _terminus_bases(seq)
        references.append(Reference(name, description, seq, segment, t12,
                                    t13))
    if not references:
        raise ValueError(f"no sequences in {path}")
    return references


_CIGAR = re.compile(r"(\d+)([MIDN=X])")


def position_maps(chosen: list[Reference], references: list[Reference],
                  minimap2: str) -> dict[str, tuple[str, np.ndarray]]:
    """For each reference not chosen, of a segment with a chosen
    reference and similar enough to align to it: the name of the chosen
    reference and, for each of its positions, the corresponding position
    there (0-based). Positions which do not align (an insertion, the ends
    beyond the alignment) continue from the nearest aligned ones."""
    by_segment = {r.segment: r for r in chosen if r.segment is not None}
    others = [r for r in references
              if r.segment in by_segment and r not in chosen]
    if not others:
        return {}
    with tempfile.TemporaryDirectory() as tmp:
        target = os.path.join(tmp, "chosen.fasta")
        query = os.path.join(tmp, "others.fasta")
        write_fasta(target, [(r.name, r.seq) for r in chosen])
        write_fasta(query, [(r.name, r.seq) for r in others])
        proc = subprocess.run(
            [minimap2, "-c", *SENSITIVE, target, query],
            capture_output=True, text=True, check=True)
    segment_of = {r.name: r.segment for r in others}
    maps: dict[str, tuple[str, np.ndarray]] = {}
    best: dict[str, int] = {}
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        name, to = f[0], by_segment[segment_of[f[0]]]
        if f[5] != to.name or f[4] != "+" or \
                int(f[9]) <= best.get(name, 0):
            continue
        best[name] = int(f[9])
        size, q, r = int(f[1]), int(f[2]), int(f[7])
        positions = np.full(size, -1, dtype=np.int64)
        cigar = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        for count, op in _CIGAR.findall(cigar):
            n = int(count)
            if op in "M=X":
                positions[q:q + n] = np.arange(r, r + n)
                q += n
                r += n
            elif op == "I":
                q += n
            else:
                r += n
        aligned = np.flatnonzero(positions >= 0)
        first, last = aligned[0], aligned[-1]
        for i in first + np.flatnonzero(positions[first:last + 1] < 0):
            positions[i] = positions[i - 1]
        # beyond the alignment: also before the first base of the chosen
        # reference (negative positions)
        positions[:first] = positions[first] - np.arange(first, 0, -1)
        positions[last + 1:] = positions[last] + \
            np.arange(1, size - last)
        maps[name] = (to.name, positions)
    return maps
