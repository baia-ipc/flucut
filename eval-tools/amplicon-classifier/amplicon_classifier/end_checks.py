"""Two checks of the primer at an end of an amplicon, which keep the
classification by mapping to the evidence flucut reads: the primer.

- A primer found where the read runs on into the genome, or ends inside
  it, can be bases of the genome which resemble the primer. It is taken
  for a primer only if its bases fit the primer better than they fit
  the genome beyond the site (the bases of the reference which the
  primer would have replaced). At a terminus the primer is the genome,
  and the check is not made.
- A primer at the end of a read whose template is not aligned next to
  it (the alignment begins farther from it than the aligner clips) is a
  primer whose site the mapping cannot tell: the end is "not located",
  as flucut leaves an end whose probe it cannot place.
"""

import edlib

from .primers import Hit, Oligo, contains_primer, search_read_start
from .flucut_rules import FlucutRules

_EQUAL = [("N", b) for b in "ACGT"] + [("R", "A"), ("R", "G")]


def primer_is_genome(seq: str, hit: Hit, ref_seq: str, site: int,
                     terminus: int) -> bool:
    """Whether the bases of `hit` in `seq` (the read oriented as the
    reference `ref_seq`, the hit ending where the template begins at
    `site` of the reference) fit the genome before the site at least as
    well as they fit the primer. `terminus`: the bases of the conserved
    terminus at the start of the reference; a site whose genome beyond
    reaches into it is not checked."""
    size = hit.end - hit.start
    if size <= 0 or site - size < terminus:
        return False
    bases = seq[hit.start:hit.end][::-1]
    genome = ref_seq[max(0, site - size - 3):site][::-1]
    found = edlib.align(bases, genome, mode="SHW", task="distance",
                        k=hit.errors, additionalEqualities=_EQUAL)
    return found["editDistance"] >= 0


def primer_not_located(seq: str, boundary: int, oligos: tuple[Oligo, ...],
                       rules: FlucutRules) -> Hit | None:
    """A primer at the start of `seq` (the read oriented from the end
    searched) whose template is not aligned: the alignment begins at
    `boundary`, and the primer was not found next to it. The primer
    begins within `read_end_window` bases of the read end, and no other
    primer lies between it and the alignment (that would be an amplicon
    joined to this one)."""
    if boundary <= 0:
        return None
    hit = search_read_start(seq[:boundary], oligos, rules)
    if hit is None or hit.end > boundary:
        return None
    if boundary - hit.end >= 12 and contains_primer(seq[hit.end:boundary],
                                                    oligos):
        return None
    return hit
