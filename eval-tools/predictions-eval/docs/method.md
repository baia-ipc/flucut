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
(`fl`, `fr`, and `ff` for a Uni12-side primer at the right end), the
origin of each end (`ol`, `or`, `of`), where the probe after each primer
mapped (`ml`, `mr`, `mf`), the category of the read (`ct`, with the
strand `fs`), the bases removed (`tl`, `tr`) and the part of a split read
(`sp`).

The mapping uses flucut's terms (amplicon-classifier: the categories,
the terminal window, the deletion threshold, the precedence) but its
own detection, so the two are compared name by name. The ends the
mapping leaves `undetermined` are excluded from every score: the
true positive rate (TPR, the share of the ends of a class flucut calls
so), the false positive rate (FPR, the ends flucut calls a class among
those not of it) and the precision are over the ends the mapping
classifies, and the excluded ends are reported beside them: how many,
their share of the ends of that side, and flucut's calls of them. Each read is matched by name with its lines of
the classifier's per-read table (`compare.py`); a part flucut wrote and
an amplicon of the mapping are compared when the read has as many of
each, in their order in the read:

- **calls of the ends** (`end_pairs.py`): the two ends of a part are
  paired with those of the amplicon by their place in the read (start
  with start, end with end), whatever side each method takes them for:
  flucut writes reads in their original orientation and puts the left
  end of a read of the minus strand (`fs` `-`) at its end. A pair is
  counted under the side the mapping gives the end (5′ or 3′), and each
  method calls it in the same words: `terminal`, `internal` or
  `no primer`. flucut also calls an end `not_located` (its `unknown`:
  a primer whose site it cannot tell); the mapping has no such class,
  and leaves an end `undetermined` where it cannot say where the end
  lies. TPR, FPR and precision of `terminal` and `internal` are over
  the ends the mapping classifies, so that an end flucut leaves not
  located or without a primer counts against the call; flucut's
  not-located ends are reported as a share of its calls, with what the
  mapping says of them, but not scored; the undetermined ends are
  excluded and counted apart. The 3′ ends are scored also apart by the
  primer the mapping finds there (Uni13, Uni12, none: flucut's tags
  `fr` and `ff`), and the primers named at the ends both call internal
  are counted. The primers of
  the pair are counted too, by flucut's tags (`fl`, `fr`, `ff`);
- **position**: `ml`/`mr`/`mf` against the mapped end, in buckets (0, 1-2,
  3-5, 6-20, more than 20 bases, other reference);
- **bases removed** (reads with one amplicon, before flucut): `tl`/`tr`
  against the bases before the template in the read;
- **category**: flucut's `ct` against the mapping's, the same seven
  names on both sides; a read which does not map is the mapping's
  `unplaced_amplicon` or `unplaced_fragment`;
- **amplicons in a read**: the parts flucut wrote against the amplicons
  mapped, `x` parts (joined amplicons that do not map) included.

The parts of a read whose number differs from the mapping's amplicons
are not compared: their ends and category are counted against
"split differently" (or "joined amplicon, not influenza"), those of a
read which does not map against "unmapped: <what its primers say>",
under the side flucut takes each end for.

The cover classes are flucut's on both sides: a 5′ terminal read and a
read internally primed at its 5′ end (`internal_5p`) or at its 3′ end
(`internal_3p`) with the strand, a deletion, a fragment (`no_primer`),
and the reads placed on no segment, which have no position.

When the reads classified are those flucut wrote, an end where flucut
found a primer is judged by its position alone (terminal within the
terminal window), and the bases removed are not compared.

flucut's positions are on its own reference records. They are placed on
the references the classifier chose by aligning the two
(`amplicon_classifier.references.position_maps()`); a record too
different to align (e.g. the other NS allele) is left out, and its reads
are counted as predicted on other references.

## The coverage flucut predicts

From its summary (the member `coverage`, the depth of each class at up
to 200 positions per segment, interpolated between them), placed on the
chosen references in the same way. Without the summary it is rebuilt
from the tags of the reads, which lack the junctions of deletions, the
position of the reads flucut placed by a probe from inside them (their
category is known from `ct`, but they are not in the coverage) and the
conserved termini kept at the ends (the span of such a rebuilt read
begins at the probe, after the terminus). A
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
| `end_pairs.py` | the ends of a part and of its amplicon, paired by their place in the read |
| `compare.py` | one read: flucut's tags against its lines of the per-read table |
| `agreement.py` | the checks and their limits |
| `subtype.py` | flucut's subtype against the mapping and IRMA |
| `summary.py` | the JSON summary, and its merge with the classifier's |
| `report*.py` | the report: verdicts, checks, subtype, tables |
| `overview.py`, `segment_coverage.py` | several samples |
| `pipeline.py` | the run |
