"""flucut's markers, found in a consensus sequence.

The markers are those flucut reads from the reads: its table
metadata/markers.yaml, read from the flucut repository at the commit
the settings name (markers_commit), so that the list has a source and a
version. Each marker is found as flucut
finds it (src/seq/markers/markers.c): by a short conserved peptide, its
anchor, which must occur exactly once in the three reading frames of
the sequence; the window lies at a fixed offset from it. The cleavage
site of HA, read by flucut beside the fusion peptide that begins HA2, is
taken from the same file.

For each marker and consensus this gives the region of the marker (the
bases whose change can change its value) and its value:

  residues      the residues of the window (IUPAC codes give e.g. I/K)
  to_stop       the last MARKER_TERMINAL_AA residues before the first
                stop codon after the window start, the stop included
  frame_length  the codons from the window start to that stop
  span          the bases from the first anchor to the second
  cleavage      the 8 residues before the fusion peptide
"""

import itertools
import re
import subprocess
from dataclasses import dataclass

import yaml
from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq

ANCHOR_NT = 24          # MARKER_ANCHOR_NT
TERMINAL_AA = 4         # MARKER_TERMINAL_AA
FIELDS = ["marker", "protein", "segment", "kind", "anchor", "anchor2",
          "offset", "window", "usual", "attention", "below", "positions",
          "numbering", "meaning"]


def metadata(repository: str, commit: str, name: str) -> list[dict]:
    """A table of flucut's metadata/ directory at a commit."""
    text = subprocess.run(
        ["git", "-C", repository, "show", f"{commit}:metadata/{name}"],
        capture_output=True, text=True, check=True).stdout
    return yaml.safe_load(text)


def load_primers(repository: str, commit: str) -> dict[str, tuple]:
    """The influenza A termini the Uni12 and Uni13 primers anneal to:
    name -> (side, bases), with the degenerate position of Uni12 kept as
    the IUPAC code. Uni12 primes the left end of a segment on the plus
    strand, Uni13 the right end."""
    seqs = {r["sequence"]: r["bases"]
            for r in metadata(repository, commit, "primers.yaml")
            if "sequence" in r}
    left = seqs.get("terminus-12-r") or seqs["terminus-12"]
    return {"Uni12": ("left", left),
            "Uni13": ("right", seqs["terminus-13"])}


def load_table(repository: str, commit: str) -> list[dict]:
    """The markers of metadata/markers.yaml at a commit of the flucut
    repository, the cleavage site last (as marker 'HA-cleavage')."""
    out, cleavage = [], None
    for rec in metadata(repository, commit, "markers.yaml"):
        if rec.get("site") == "cleavage":
            cleavage = {
                "marker": "HA-cleavage", "protein": "HA", "segment": 4,
                "kind": "cleavage", "anchor": rec["fusion_peptide"],
                "offset": -int(rec["site_nt"]), "window": int(rec["site_nt"]),
                "positions": "the {} residues before HA2".format(
                    int(rec["site_nt"]) // 3),
                "numbering": "residues before the fusion peptide that begins "
                             "HA2",
                "meaning": "a run of basic residues is the cleavage site of a "
                           "highly pathogenic H5 or H7 virus"}
        elif "marker" in rec:
            out.append({k: rec.get(k, "") for k in FIELDS})
    if cleavage:
        out.append({k: cleavage.get(k, "") for k in FIELDS})
    return out


def pattern_regex(pattern: str) -> re.Pattern:
    """A peptide pattern of the table (residues, '.', classes such as
    [AS]) as a regular expression matching at every overlapping
    position."""
    return re.compile(f"(?=({pattern}))")


def translate_plain(nt: str) -> str:
    """Translation of the whole codons of nt; codons with anything but
    A, C, G, T become X."""
    out = []
    for i in range(0, len(nt) - 2, 3):
        codon = nt[i:i + 3]
        out.append(str(Seq(codon).translate()) if set(codon) <= set("ACGT")
                   else "X")
    return "".join(out)


def unique_peptide(seq: str, pattern: str) -> int | None:
    """0-based position of the first base of the pattern in seq if it
    occurs exactly once in the three frames together, else None."""
    rx, hits = pattern_regex(pattern), []
    for frame in range(3):
        aa = translate_plain(seq[frame:])
        hits += [frame + 3 * m.start() for m in rx.finditer(aa)]
    return hits[0] if len(hits) == 1 else None


def call_codon(codon: str) -> str:
    """Amino acid(s) of a codon with IUPAC codes ('I', 'I/K'); X if a
    base is N or the codon has a gap."""
    if len(codon) != 3 or "-" in codon:
        return "X"
    options = [ambiguous_dna_values.get(b, "N") for b in codon.upper()]
    if any(o == "N" or len(o) == 4 for o in options):
        return "X"
    aas = sorted({str(Seq("".join(c)).translate())
                  for c in itertools.product(*options)})
    return "/".join(aas)


@dataclass
class Anchored:
    """Where a marker lies in a reference: the first base of its anchor
    and of its window (0-based), and of its second anchor for a span."""
    anchor: int
    window: int
    anchor2: int | None = None


def anchor_in(marker: dict, seq: str) -> Anchored | None:
    """Where a marker lies in a reference sequence, as flucut finds it:
    the anchor peptide must occur exactly once in the three reading
    frames, and the window lies at the offset given in the table."""
    pos = unique_peptide(seq, marker["anchor"])
    if pos is None:
        return None
    off = int(marker["offset"] or 0)
    start = pos + off if off < 0 else pos + ANCHOR_NT + off
    if start < 0 or start + int(marker["window"]) > len(seq):
        return None
    if marker["kind"] != "span":
        return Anchored(pos, start)
    pos2 = unique_peptide(seq, marker["anchor2"])
    return None if pos2 is None else Anchored(pos, start, pos2)


@dataclass
class Found:
    start: int | None       # 0-based, first base of the region
    end: int | None         # 0-based, exclusive
    value: str
    status: str


def _first_stop(nt: str) -> int | None:
    """Codon index of the first stop codon (plain bases) in nt."""
    for i in range(0, len(nt) - 2, 3):
        if translate_plain(nt[i:i + 3]) == "*":
            return i // 3
    return None


def find(marker: dict, where: Anchored | None, positions: dict[int, int],
         plain: str, amended: dict[int, str]) -> Found:
    """The region and value of a marker in a consensus.

    The marker is placed on the reference (where), as flucut places it,
    and carried to the consensus by the alignment of the two
    (positions: 0-based reference position -> 0-based consensus
    position). The value is read from the amended consensus (amended:
    1-based consensus position -> the call), so that a masked or mixed
    position is read as such; the stop codon of a to_stop or
    frame_length marker is sought in the consensus itself."""
    if where is None:
        return Found(None, None, "", "marker not placed on the reference")
    kind = marker["kind"]
    if kind == "span":
        first, second = _anchor_at(positions, where.anchor), \
            _anchor_at(positions, where.anchor2)
        if first is None or second is None:
            return Found(None, None, "", "an anchor is not in the consensus")
        return Found(first, second, str(second - first), "ok")
    anchor = _anchor_at(positions, where.anchor)
    if anchor is None:
        return Found(None, None, "", "the anchor is not in the consensus")
    # the window lies beside the anchor in the consensus itself, not at
    # the positions of the reference: a site whose length varies between
    # viruses, such as the cleavage site, is read whole
    off = int(marker["offset"] or 0)
    start = anchor + off if off < 0 else anchor + ANCHOR_NT + off
    window = int(marker["window"])
    if start < 0 or start + window > len(plain):
        return Found(None, None, "", "the window is not in the consensus")
    if kind in ("residues", "cleavage"):
        calls = "".join(amended.get(start + i + 1, "N")
                        for i in range(window))
        aa = [call_codon(calls[i:i + 3]) for i in range(0, window, 3)]
        value = "".join(a if len(a) == 1 else f"[{a}]" for a in aa)
        return Found(start, start + window, value, "ok")
    calls = "".join(amended.get(i + 1, "N")
                    for i in range(start, min(start + window, len(plain))))
    stop = _first_stop(plain[start:start + window])
    if stop is None:
        return Found(start, start + window, "", "no stop codon in the window")
    end = start + 3 * stop + 3
    if kind == "frame_length":
        return Found(start, end, str(stop), "ok")
    first = max(0, stop - TERMINAL_AA)
    aa = [call_codon(calls[3 * i:3 * i + 3]) for i in range(first, stop + 1)]
    return Found(start, end, "".join(a if len(a) == 1 else f"[{a}]"
                                     for a in aa), "ok")


def _anchor_at(positions: dict[int, int], anchor: int) -> int | None:
    """The consensus position of the first base of an anchor, taken
    from a later base of it when the first is not aligned (the anchor is
    conserved, so its bases are aligned one to one)."""
    for i in range(ANCHOR_NT):
        got = positions.get(anchor + i)
        if got is not None:
            return got - i
    return None


def anchor_in_consensus(marker: dict, plain: str) -> bool:
    """Whether the anchor peptide itself is still in the consensus,
    exactly once: a tool reading the marker from the consensus alone,
    without a reference, finds the position only then."""
    return unique_peptide(plain, marker["anchor"]) is not None


def attention(marker: dict, value: str) -> str:
    """'yes' if a value carries a residue (or a frame length) worth a
    look, 'possible' if only one of the options of an ambiguous residue
    does, 'no' otherwise, '' where the table gives no rule."""
    if not value:
        return ""
    if marker["kind"] == "frame_length":
        below = int(marker["below"] or 0)
        return ("yes" if int(value) < below else "no") if below else ""
    watch = str(marker["attention"] or "")
    if marker["kind"] != "residues" or not watch:
        return ""
    residues = re.findall(r"\[[^]]*\]|.", value)
    hit = "no"
    for w, r in zip(watch, residues):
        if w == ".":
            continue
        options = r.strip("[]").split("/")
        if options == [w]:
            return "yes"
        if w in options:
            hit = "possible"
    return hit
