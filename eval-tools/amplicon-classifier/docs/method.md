# How it works

## The idea

flucut decides from a probe: the 32 bases after a primer are located in
the references, and the read is drawn in the coverage plot from that
position and its length. That is fast, and approximate. Here each read
is aligned in full, so that every statement about a read rests on its
alignment:

- where its template begins and ends on the segment, to the base;
- whether a primer lies exactly there, and which one;
- which bases of the reference it covers, and which it lacks.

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
3. **Amplicons** (`amplicons.py`). The alignments of a read are grouped
   into amplicons. Consecutive alignments on the same segment and
   strand, in order, with no primer between them, are one template; if
   the reference between them has at least 80 bases more than the
   read, that is a deletion (`--min-deletion`; the smallest junction
   flucut accepts, above the deletions a sample can have with respect
   to its reference, such as 60 bases in the stalk of an avian
   neuraminidase). Bases of the read which fit both flanks of
   a deletion are counted once, with the second flank. A flank of
   fewer than 30 bases cannot be mapped: a primer followed by bases of
   the segment next to its terminus, then by the alignment of the rest
   of the read at least 80 bases farther, is such a flank, and the end
   is terminal, by flucut's rule. The flank must have at least 8 bases,
   differ from the template at the terminus at most at one base in its
   first 8, and at one more in each further 8 bases or part of them (an
   insertion or deletion of the read counts as one difference), and
   differ from the reference
   before the rest of the read by a third of its bases, and at least
   3, more than from the terminus: at a site of internal priming whose
   next bases look like the terminus, the flank is the site itself; for
   the same reason the flank is dropped where the alignment of the rest
   runs on along the reference into it (an ungapped extension, +2 per
   agreeing base, -4 per other) over 3 or more bases, leaving fewer
   than 8.
   This holds also where the primer is close enough to the alignment to
   pass for bases the aligner clipped (step 4): a deleted genome which
   keeps only the last 9 bases of HA would otherwise look like internal
   priming. A primer between two
   alignments means two amplicons joined end to end.
4. **Primers** (`primers.py`). At each end of an amplicon the conserved
   terminus of each primer (Uni12 `AGCRAAAGCAGG`, Uni13
   `AGTAGAAACAAGG`) is searched where the alignment begins, with up to
   20% errors. Only the terminus is searched, not a tail, so the result
   does not depend on the primer scheme. The primer may lie inside the
   alignment (its bases match the reference at a terminus, and mostly
   at an internal site) or just before it; near a terminus, where a
   sample can differ much from the reference and the alignment begins a
   few bases inside the segment, anywhere out to the terminus. The
   position of the end is that of the first base after the primer, read
   from the alignment. Within 100 bases of an end of the read a primer
   can be cut short, by flucut's rule: up to half of its outer bases
   missing (at least 8 left, one error fewer allowed), and at the edge
   of the read the rest may overhang it, with the errors allowed reduced
   in proportion. Three checks keep the primer to what flucut would call
   one (`end_checks.py`): a primer overhanging the read with fewer than
   7 bases inside it (`--min-edge-bases`) is kept only at a terminal
   end; at an internal end, a "primer" whose bases differ from the
   reference before the site less than from the primer, or which, with
   8 to 20 bases of the read outside it, differs from the reference
   there by at most its own errors plus 40% of those outside bases, is
   genome, not primer (a read which runs on through a primer-like
   stretch, or ends in one); at an internal end, a Uni12 primer facing
   the 3' end with bases of the read beyond it is a primer only if it is
   the whole primer without errors (a read which runs on past a
   primer-like site); and a primer at an end of the read whose template is not
   aligned next to it is kept, with its site *not located*.
5. **Origin of an end** (`flucut_rules.py`). An end with a primer is
   *terminal* if its first template base lies at most 10 bases from
   the conserved terminus of its reference (`--terminal-window`,
   counted from the terminus: the base right after it is at distance 0;
   the terminus is searched in the first and last 20 bases of the
   record, and a record without it counts from its own first or last
   base), *internal*
   farther inside, *not located* if the template next to the primer is
   not aligned. An end without a primer has no origin: where a read
   ends is not evidence, as for flucut. The amplicon then gets
   flucut's category, by flucut's precedence: `deletion` (at least 80
   bases of the reference missing), else `internal_5p` (the Uni12-side
   primer at the 5′ end is internal), else `internal_3p` (the primer at
   the 3′ end, Uni13-side or Uni12-side, is internal), else `full` (the
   5′ primer is at the terminus), else `fragment`. A read which does
   not map is `unplaced_amplicon` if it has a primer at both ends and a
   template within 80 bases of the length of one segment (nearer to it
   than to any other), `unplaced_fragment` otherwise. As in flucut, the
   5′ end counts only a Uni12-side primer: a Uni13-side primer there is
   reported, but the end has no primer in flucut's terms.
6. **Coverage** (`pipeline.py`). The aligned intervals of each
   amplicon, by category.
7. **Outputs** (`analysis.py`, `table.py`, `summary.py`). Each amplicon
   is a line of the per-read table; the counts make the summary. The
   subtype of the mapping is the H of the HA reference chosen and the N
   of the NA reference chosen (`subtype.py`).

The comparison with flucut is in
[predictions-eval](../../predictions-eval/docs/method.md), the one with
IRMA in [irma-before-after](../../irma-before-after/README.md).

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
| `flucut_rules.py` | the rules mirrored from flucut, with their values: terminal window, errors, cut-short and overhanging primers, genome sites, flanks at a junction, the names of the ends |
| `primers.py` | primers, controls, search |
| `end_checks.py` | a primer which is genome; a short overhang; a primer whose site is not located |
| `short_flanks.py` | flanks too short to map, at a deletion next to a terminus |
| `amplicons.py` | alignments of a read to amplicons, ends, categories |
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
