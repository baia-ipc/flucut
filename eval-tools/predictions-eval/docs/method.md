# How it works

## flucut's names in one place

Every name of flucut's output this package reads is written in
`flucut_names.py` only: the values of the tag `ct`, the classes of the
coverage in `flucut_summary.json`, the categories of
`written_by_category`, and the cover classes into which flucut's reads
are drawn here. When flucut renames or adds a class, that module is the
one to change.

Outputs of flucut written before its categories were renamed say
`internal` (now `internal_5p`), `unplaced` (`unplaced_amplicon`),
`unknown` (`unplaced_fragment`), `internal_plus`/`internal_minus`
(`internal_5p_plus`/`minus`). `STORED_NAMES` in the same module maps
them, and the readers translate through it, so outputs of both
spellings are compared alike: a stored result and a rerun of the same
sample give the same comparison.

## Read by read

The reads flucut wrote carry its call in their titles: the primers found
(`fl`, `fr`), the origin of each end (`ol`, `or`), where the probe after
each primer mapped (`ml`, `mr`), the category of the read (`ct`, with the
strand `fs`), the bases removed (`tl`, `tr`) and the part of a split read
(`sp`). A Uni12-side primer found at the right end, where there is no
Uni13-side primer, has its own tags (`ff`, `of`, `mf`) and is compared as
a third end with the right end of the mapping when that carries Uni12.

flucut's categories (`ct`) are drawn into cover classes: a full template
and a read internally primed at its 5′ end (`internal_5p`) or at its 3′
end (`internal_3p`) with the strand, a deletion, a fragment (no primer at
the 5′ end), and the reads placed on no segment (`unplaced_amplicon`,
`unplaced_fragment`), which have no position. `internal_3p` has the
origin "internally primed", as the classifier's `internal3`. Each read is matched by name with its lines of the classifier's
per-read table (`compare.py`):

- **origin of each end**: flucut's `ol`/`or`/`of` against the origin of
  the end with that primer in the mapping;
- **position**: `ml`/`mr`/`mf` against the mapped end, in buckets (0, 1-2,
  3-5, 6-20, more than 20 bases, other reference);
- **bases removed** (reads with one amplicon, before flucut): `tl`/`tr`
  against the bases before the template in the read;
- **class**: flucut's cover class against the classifier's class;
- **amplicons in a read**: the parts flucut wrote against the amplicons
  mapped, `x` parts (joined amplicons that do not map) included.

When the reads classified are those flucut wrote, an end is judged by
its position alone, and the bases removed are not compared.

flucut's positions are on its own reference records. They are placed on
the references the classifier chose by aligning the two
(`amplicon_classifier.references.position_maps()`); a record too
different to align (e.g. the other NS allele) is left out, and its reads
are counted as predicted on other references.

## The coverage flucut predicts

From its summary (the member `coverage`, the depth of each class at up
to 200 positions per segment, interpolated between them), placed on the
chosen references in the same way. Without the summary it is rebuilt
from the tags of the reads, which lack the junctions of deletions and
the position of the reads flucut placed by a probe from inside them
(their category is known from `ct`, but they are not in the coverage). A
read flucut places on no segment has no position and draws no depth in
either method.

## Checks

`agreement.py` turns each comparison into a check: a share, what it is
a share of, and limits that give its state; fewer than 20 cases are not
judged. A segment agrees when flucut gives it the same state (complete,
partial, low depth, not found) and its depth is within the limits.

The subtype (`subtype.py`) is flucut's against the mapping's, on HA and
NA only: the same, different, or cannot be told (too few reads on HA or
NA, or flucut assigned none). The references of the other segments are
compared as information, and the subtype each IRMA run assembled is
shown beside them.

## Code

| module | role |
|---|---|
| `flucut_names.py` | every name of flucut's output |
| `flucut_tags.py` | reading the tags of flucut's reads; the span flucut gives a read |
| `flucut_summary.py` | the section of a sample in flucut_summary.json and its coverage |
| `compare.py` | one read: flucut's tags against its lines of the per-read table |
| `agreement.py` | the checks and their limits |
| `subtype.py` | flucut's subtype against the mapping and IRMA |
| `summary.py` | the JSON summary, and its merge with the classifier's |
| `report*.py` | the report: verdicts, checks, subtype, tables |
| `overview.py`, `segment_coverage.py` | several samples |
| `pipeline.py` | the run |
