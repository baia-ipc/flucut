"""Checks of the primer at an end of an amplicon, which keep the
classification by mapping to the evidence flucut reads: the primer.

- A primer found where the read runs on into the genome, or ends inside
  it, can be bases of the genome which resemble the primer. At an
  internal end, a match closer to the reference before the site than to
  the primer is genome. The match and the bases of the read outside it
  are also compared with the reference there: the bases outside a real
  primer are its tail, an adapter or the end of the read, and differ
  from the reference at about three in four, while those of a genome
  site continue the reference. The rule and its values are flucut's
  (see flucut_rules). At a terminal end the primer is the genome, and
  the check is not made.
- A match of which only a few bases are inside the read, the rest
  overhanging its edge, fits a broken read end by chance: it is a primer
  only at a terminal end.
- A primer at the end of a read whose template is not aligned next to
  it (the alignment begins farther from it than the aligner clips) is a
  primer whose site the mapping cannot tell: the end is "not located",
  as flucut leaves an end whose probe it cannot place.
"""

import edlib

from .primers import Hit, Oligo, contains_primer, search_read_start
from .flucut_rules import FlucutRules

_EQUAL = [("N", b) for b in "ACGT"] + [("R", "A"), ("R", "G")]


def _differences(bases: str, ref_seq: str, site: int) -> int:
    """The edit distance of `bases` (read towards the site) to the
    reference ending before `site`, aligned backwards from the site; bases
    beyond the start of the reference differ."""
    genome = ref_seq[max(0, site - 2 * len(bases) - 8):site][::-1]
    if not genome:
        return len(bases)
    found = edlib.align(bases[::-1], genome, mode="SHW", task="distance",
                        additionalEqualities=_EQUAL)
    return found["editDistance"]


def primer_is_genome(seq: str, hit: Hit, ref_seq: str, site: int,
                     rules: FlucutRules) -> bool:
    """Whether the match `hit` in `seq` (the read oriented as the
    reference `ref_seq`; the template begins at `site` of the reference,
    an internal position) is a site of the genome rather than a primer:
    its own bases differ from the reference less than from the primer
    (a primer cut short at the read end: by fewer than its errors plus
    `cut_primer_margin`); or, with at least `genome_min_outside` bases
    of the read outside it (up to `genome_outside`), the match and those
    bases differ from the reference by at most its errors plus
    `genome_max_difference` of the bases outside."""
    span = hit.end - hit.start
    if span <= 0:
        return False
    margin = rules.cut_primer_margin if hit.missing else 0
    if _differences(seq[hit.start:hit.end], ref_seq, site) < \
            hit.errors + margin:
        return True
    outside = seq[max(0, hit.start - rules.genome_outside):hit.end]
    beyond = len(outside) - span
    if beyond < rules.genome_min_outside:
        return False
    return _differences(outside, ref_seq, site) <= \
        hit.errors + rules.genome_max_difference * beyond


def short_overhang(hit: Hit | None, rules: FlucutRules) -> bool:
    """Whether `hit` overhangs the edge of the read with fewer than
    `min_edge_bases` bases inside it."""
    return hit is not None and hit.overhang and \
        hit.end - hit.start < rules.min_edge_bases


def primer_not_located(seq: str, boundary: int, oligos: tuple[Oligo, ...],
                       rules: FlucutRules, gap: int) -> Hit | None:
    """A primer at the start of `seq` (the read oriented from the end
    searched) whose template is not aligned: the alignment begins at
    `boundary`, more than `gap` bases (those the aligner clips) after
    the primer, which was therefore not searched there. The primer
    begins within `read_end_window` bases of the read end, and no other
    primer lies between it and the alignment (that would be an amplicon
    joined to this one)."""
    if boundary <= 0:
        return None
    hit = search_read_start(seq[:boundary], oligos, rules)
    if hit is None or boundary - hit.end <= gap or \
            short_overhang(hit, rules):
        return None
    if boundary - hit.end >= 12 and contains_primer(seq[hit.end:boundary],
                                                    oligos):
        return None
    return hit
