# How it works

## The idea

The classifier uses the map information: where the whole read lies on
the reference. flucut must decide from a short probe next to the
primer, without mapping, and needs heuristics for it. The classifier
has the alignment of the entire read, so it needs none of them: the
place of each end, a deletion, a read that runs on past a primer-like
site are read from the alignment. It shares with flucut only what
defines the classes: their names, the terminal window and where it is
measured, what a deletion read is, and the precedence between
categories (`flucut_classes.py`). An end it cannot classify by these
simple means is *undetermined*, and is left out of the comparison with
flucut.

## Steps

1. **References** (`references.py`, `reference_choice.py`). Complete
   segment references are needed: the consensus of IRMA does not include
   the segment ends, and can be the sequence of a deleted genome or of
   joined amplicons. They are an input. `choose-references` takes from a
   reference set of several subtypes the record of each segment to
   which a sample of the reads maps best. With `--adapt` it is then
   given the bases of the sample: 200,000 reads are mapped, each position
   where most reads agree on another base takes it, and this is
   repeated until nothing changes. The first and last 20 aligned bases
   of each read are left out: under a primer they are the primer's, and
   at a strong internal priming site they would write the primer into
   the reference. Insertions and deletions are not
   applied, so positions stay those of the database record.
2. **Mapping** (`mapping.py`). minimap2, with short k-mers (the
   references are a few kilobases; short templates must map), without
   secondary alignments, and without joining chains over gaps of more
   than 100 bases: the two flanks of a deleted genome are then reported
   as two alignments, and joined in the next step. The records can be
   kept (`kept_alignments.py`) and classified again without mapping.
3. **Amplicons and ends** (`amplicons.py`, `ends.py`,
   `flucut_classes.py`). See [Method](#method).
4. **Reads which do not map** (`unmapped.py`). A read is
   `unplaced_amplicon` if it has a primer within 100 bases of each end
   and a template within 80 bases of the length of one segment (nearer
   to it than to any other), `unplaced_fragment` otherwise.
5. **Coverage** (`pipeline.py`). The aligned intervals of each
   amplicon, by category.
6. **Outputs** (`analysis.py`, `table.py`, `summary.py`). Each amplicon
   is a line of the per-read table; the counts make the summary. The
   subtype of the mapping is the H of the HA reference chosen and the N
   of the NA reference chosen (`subtype.py`).

The comparison with flucut is in
[predictions-eval](../../predictions-eval/docs/method.md), the one with
IRMA in [irma-before-after](../../irma-before-after/README.md).

## Method

Consecutive alignments of a read on the same reference record and
strand, in order and with no primer in the read between them, form one
amplicon (two records of one segment are never joined);
an amplicon whose alignment lacks at least 80 bases of the reference
has an internal deletion. The place of each end is its first aligned
template base: terminal when it lies at most 10 bases inside the
segment from the conserved terminus (the base right after the terminus
is at distance 0; a reference record without the terminus counts from
its own first or last base), internal farther inside. The primer of an
end is the conserved terminus of Uni12 (`AGCRAAAGCAGG`) or Uni13
(`AGTAGAAACAAGG`), found by edit distance at the start of the
alignment, in the unaligned read bases before it or in the aligned ones
(at a terminus, and partly at a priming site, the primer matches the
reference and is aligned); a match counts only when at most 3 aligned
read bases, which continue the reference, lie on its outer side, so
that a read running on through a primer-like stretch of genome does not
end at it. The read bases between the primer and the first aligned base
are template too, so the end lies that many bases farther out than the
alignment begins. When more than 5 such bases lie between them, they
are aligned on their own to the template beside the terminus (whole
read stretch, free end on the reference): with at most 40% differences
the end is terminal (at the 3′ end only after Uni13) and the amplicon
lacks the reference between them and the alignment (a deletion when at
least 80 bases), otherwise the end is *undetermined*: when the read
beside a primer does not align, the mapping cannot say where the end
lies, so it gives no verdict. A primer before an alignment is looked for
only in the last 100 bases of the read (as in a read without alignment),
so that a chance match far from the end does not count.

**The 5′ end.** The primer is the one of the two with the fewest edits,
at most 2. At a terminus the primer is the terminus itself, so an
alignment that covers at least 6 of its bases gives the end its primer,
whole or cut short.

**The 3′ end.** Uni13 is searched first, Uni12 only where Uni13 is not
found within its limit; at a terminus Uni12 is not a primer of the 3′
end. In order: Uni13 with at most 2 edits; the aligned terminus, as at
the 5′ end; Uni13 whole (13 read bases) with up to 3 edits at the
terminus; Uni12 with at most 2 edits inside the segment. An end is:

1. *terminal* when its alignment ends at most 10 bases from the
   terminus and the read carries Uni13 there: with at most 2 edits
   (missing bases count as edits), or whole with at most 3 edits over
   its 13 read bases; or the alignment covers 6 or more terminus bases,
   which are the primer, whole or cut short;
2. *terminal* on a deletion read when the read carries Uni13 inside the
   segment and the 4 to 12 read bases beside it (at most one mismatch
   in 6) are the template beside the terminus and differ from the
   reference at the place at 2 bases or more: the junction lies there;
3. *internal* when the read carries Uni13, or else Uni12, with at most
   2 edits inside the segment, and (a) the reference beside the end
   matches the primer's 3′ end, 3 of its 4 bases next to the template,
   at the place or 1 base off, and (b) the read's primer stretch has
   fewer edits from the primer than from the reference beyond the place
   (the stretch whole against a prefix of the reference there, at the
   place or 1 base off);
4. *without a primer* when no primer is found within these limits, or
   the read's stretch has fewer edits from the reference than from the
   primer: the read ends at genome which reads like the primer. Both
   cases follow the rules of both ends below;
5. *undetermined* when the read's stretch is as close to the reference
   as to the primer, or the reference does not match the primer's 3′
   end, or by the rules of both ends below.

**Both ends.** An end without a primer is *undetermined* when 6 to 12
read bases lie before its alignment, where a primer cut short may lie,
when its alignment reaches the terminal window with fewer terminus
bases left, where a primer may have been trimmed, or when another
alignment of the same read lies there (a rearranged read); otherwise it
has *no primer*. Each end is thus terminal, internal, without a
primer, or undetermined. The amplicon takes flucut's category by
flucut's precedence: `deletion`; else `internal_5p` (an internal Uni12
primer at the 5′ end); else `internal_3p` (an internal Uni13 or Uni12
primer at the 3′ end); else `terminal_5p` (a terminal primer at the 5′ end);
else `fragment`; it is `undetermined` when the end that decides is
undetermined. As in flucut, the 5′ end counts only a Uni12 primer.
Alignments of fewer than 30 bases are ignored.

The constants were chosen on three simulated samples (H1N1 and H3N2,
R9 and R10 error profiles, 200,000 reads each), where the errors of the
classifier against the truth can be counted (the flank threshold on
real deletion reads, which the simulation lacks); they are fixed values:

| constant | value | chosen because |
|---|---|---|
| `primers.MAX_ERRORS` | 2 | 3 edits find 2% more internal ends but call internal 7 times as often by chance; 1 edit misses 5% |
| `ends.CLIP_SLACK` | 5 | 2 and 10 give the same calls within 0.5% |
| `ends.MAX_OUTER_ALIGNED` | 3 | the class definition shared with flucut: a primer-like match with 4 or more read bases beyond it that continue the genome is not a read end |
| `ends.FLANK_MAX_DIFF` | 0.4 | random bases differ from the template beside the terminus at 40–60% (none below 40% for 40 bases or more); the flanks of deletion reads at 10–45%, most below 40% (NA 5′ ends of Run_25 barcode01: 90%; NS 3′ ends of Run_30 barcode22: 98%) |
| `ends.TERMINAL_BASES`, `TERMINAL_BASES_PER_MISMATCH`, `NOT_THE_PLACE` | 4–12, 6, 2 | the 3′ flank of deletion reads is 4–12 bases between the primer and the junction; Nanopore errors allow one mismatch in 6; 2 differences from the reference at the place keep real sites whose own template resembles the terminus |
| `ends.TERMINAL_MAX_ERRORS` | 3 | the edits of Uni13 whole at a terminus (13 read bases), as measured on read stretches of whole primers; a primer cut short is found only with at most 2 edits (its missing bases counted) or by the aligned terminus |
| `ends.SITE_PRIMER_END`, `SITE_SHIFT` | 3 of 4, 1 | every listed real 3′ site passes (PA 2116, PB1 305, HA 63, NS 366, NA 729); without the shift the simulated sites fail at 2.4% of their R9 ends, mostly places 1 base off, and at 0.25% with it |
| `ends.MIN_PRIMER` | 6 | the simulation keeps a cut primer of 6 bases or more; 8 loses 1.7% of the terminal ends |
| `flucut_classes.TERMINAL_WINDOW`, `MIN_DELETION` | 10, 80 | flucut's definitions of the classes |

## Chance matches

A primer of 12 bases with two errors allowed is sometimes found by
chance. Each search is therefore repeated with control sequences: the
bases of the primer in another order, at least 5 edits from the primers
and their usual tails. Their hits are chance matches, and their rate is
reported. A control can resemble an adapter of a library; three are
used and the middle rate is reported.

## How it is checked

On reads simulated by `read-simulation simulate`, which records where each
base of each read comes from, the check counts the ends with a primer at
a terminus and at the internal site that are found as such, the terminal
ends taken for internal and the reverse, the template length with both
primers found (exact and within 2 bases), the position of the internal
priming site, and the primer dimers recognized. The primers not found
are those with more than two errors (the reads of the simulation can
have more errors than R10 reads). Run it with
`tests/simulation_check.py`; a small version is part of the tests.

## Limits

- Reads of whole amplicons (Nanopore) are assumed. Illumina fragments
  map, but most have no primer, and paired reads are not handled.
- With only the reads written by flucut, the primers are gone: the
  origin of the ends cannot be told from them.
- A reference far from the sample in its untranslated regions makes the
  ends less exact. The read identity in the report tells how close the
  adapted reference is.
- Internal priming within the terminal window counts as terminal.
- At the 3′ end, a read which ends at a stretch of genome reading like
  a primer has no primer there when its last bases are closer to the
  genome than to the primer, and is undetermined when they are as close
  to both: the mapping cannot tell an annealed primer from genome which
  reads like it, unless the read itself does.
- The reads which do not map are described (primers, groups, a typical
  sequence), not identified.
- The subtype is the one named by the closest reference of the set: a
  subtype without a reference in the set cannot be found.

## Code

| module | role |
|---|---|
| `seqio.py` | FASTA and FASTQ reading |
| `references.py` | references: loading, termini, position maps |
| `mapping.py` | minimap2 and its alignments |
| `kept_alignments.py` | alignments kept in a directory: making them, checking they still hold, reading them |
| `reference_choice.py` | the choice of the references of a sample (`choose-references`), their adaptation, the record of the choice |
| `flucut_classes.py` | what defines the classes, shared with flucut: names, terminal window, deletion, precedence |
| `primers.py` | primers, controls, search |
| `ends.py` | the call of one end of an amplicon |
| `amplicons.py` | alignments of a read to amplicons, their deletions and categories |
| `unmapped.py` | reads which do not map: their primers and category |
| `analysis.py` | counting and the lines of the per-read table, in worker processes |
| `table.py` | the per-read table: its columns, and reading it back |
| `offtarget.py` | groups of amplicons which are not influenza |
| `subtype.py` | the subtype of the mapping |
| `summary.py` | the JSON summary |
| `outputs.py` | an output directory, as the comparison packages open it |
| `origins.py` | the cover classes, the four read origins; depth and state of a segment |
| `report.py`, `report_subtype.py`, `report_details.py` | the HTML report: its cards, the subtype, the tables shown on request |
| `report_segments.py` | the strip of a segment, with what a comparison adds to it |
| `plots.py`, `html.py`, `style.py` | plots, HTML helpers, stylesheet (used by the reports of all three packages) |
| `cli.py` | what the commands share |
| `pipeline.py` | the run |
