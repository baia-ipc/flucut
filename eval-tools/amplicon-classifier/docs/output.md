# Outputs and report

## The report

`classifier_report.html` is one self-contained file (inline plots, light
and dark themes). It goes from the sample at a glance to the details;
every section and box folds (click its title). The page explains its
terms in "Terms used in this page", at its end.

Conventions:

- **measured** is what the mapping shows.
- Read origins have the colours of the report of flucut: 5′ terminal
  (blue), internally primed (magenta), internal deletion (violet),
  other (grey).
- Every percentage names what it is a share of. `0.0%` and `100.0%`
  mean exactly none and exactly all; a share which is not zero but
  below 0.1% is written `<0.1%`, one above 99.9% but not all `>99.9%`.

**The sample, measured.**

- *Badges and tiles*: segments complete (at least 90% of the positions
  at 50× or more), what deserves attention (amplicons of another
  template, internal priming, internal deletions), the main numbers.
- *Subtype*: the H of the HA reference the reads map to best and the N
  of the NA reference, with the reads behind each (of the first 20,000
  reads, those which map to references of that type) and the next type
  (a mixed sample, or a weak call). With fewer than 20 reads on HA or NA
  the subtype cannot be told. The other segments are listed with their
  reference and the subtype of its strain, as information.
- *Reads*: what the reads are (influenza, other amplicons, not mapped,
  primer dimers), the amplicons by origin and the primers found.
- *Internal priming sites*: the largest sites. A site whose template
  differs from the primer terminus at more than 5 bases is not listed,
  because the primer cannot have annealed there (often it is the
  junction of a deleted genome whose other flank is too short to align).
  The report says how many sites and reads were left out;
  `--max-site-mismatches all` lists them again, and a number changes
  the limit.
- *Segments*: one strip per segment: the numbers at the left, the
  coverage by read origin in the middle (the vertical line is the
  largest internal priming site, the red bar the positions below 50×),
  the lengths of the complete amplicons at the right.

**All numbers** (folded): references, ends of the amplicons, primer
search (errors, chance matches measured with control sequences, bases
before the primers), internal priming sites with the template under the
primer, complete amplicons, amplicons by category, internal deletions,
ends without a primer, amplicons which are not influenza.

## The per-read table

`reads.tsv.gz` has one line per amplicon of each read, and one line for
a read which does not map. Positions are 1-based; `.` is none.

| column | content |
|---|---|
| `read`, `unit`, `units` | the read, the number of the amplicon in it, the amplicons in it (0: not mapped) |
| `read_length` | bases of the read |
| `reference`, `strand` | the segment reference and the strand of the read |
| `left_position`, `right_position` | first and last template base on the reference |
| `left_primer`, `right_primer` | the primer before the left end, after the right end (`Uni12`, `Uni13`) |
| `left_primer_errors`, `right_primer_errors` | errors in the primer |
| `left_origin`, `right_origin` | with a primer: `terminal` or `internal`; `undetermined` where the mapping cannot classify the end (with or without a primer, e.g. the template next to the primer is not aligned); `.` without a primer |
| `left_distance`, `right_distance` | template bases from the conserved terminus of that side (0: the first base after it) |
| `template_length` | bases of the read between the two ends |
| `deletions` | deleted intervals of the reference (inclusive) |
| `category` | flucut's category of the amplicon, or of a read which does not map (below) |
| `unmapped` | for a read which does not map, what its primers say: `dimer` (two primers, fewer than 30 bases between), `offtarget` (two primers, a template between), `one_primer`, `no_primer` |
| `identity` | of the aligned bases to the reference |
| `template_from`, `template_to` | the template in the read as sequenced (inclusive) |
| `parts` | the amplicons of the read in the order of the read: unit numbers, `x` for an amplicon joined to them which does not map (e.g. `1,x,2`) |
| `cut_class` | what cutting the amplicon at its deletions leaves for an assembler that discards reads shorter than its minimum length (`--irma-config`, `--min-part-length`): `uncut` (no deletion), `cut` (every part long enough, or no minimum given), `cut_short_end` (a part at an end of the template is too short), `cut_short_between` (a part between two deletions is too short); `.` for a read which does not map |

Left and right are those of the reference (its plus strand), whatever
the orientation of the read: left is the 5′ end (Uni12 side), right the
3′ end (Uni13 side). The categories are flucut's (its tag `ct`), defined
from the mapping and taken in flucut's order (the first that applies):

| `category` | meaning | origin |
|---|---|---|
| `deletion` | at least `--min-deletion` bases of the reference missing | internal deletion |
| `internal_5p` | a Uni12-side primer at the 5′ end, inside the segment | internally primed |
| `internal_3p` | a primer at the 3′ end (Uni13-side, or Uni12-side on the other strand), inside the segment; the 5′ end not | internally primed |
| `terminal_5p` | a Uni12-side primer at the 5′ end, at the terminus; the 3′ end may be missing | 5′ terminal |
| `fragment` | mapped, without a 5′ primer | other |
| `undetermined` | mapped, but the end that decides the category is undetermined (see [How it works](method.md)) | other |
| `unplaced_amplicon` | not mapped: a primer at both ends, the length of one segment | other |
| `unplaced_fragment` | not mapped, any other read | other |

An end is terminal when its template begins at most 10 bases from the
conserved terminus, as flucut defines it (see
[How it works](method.md)). In flucut's tags, the primer of the left end
is `fl`, a Uni13-side primer at the right end `fr`, a Uni12-side primer
at the right end `ff`; a Uni13-side primer at the left end has no tag in
flucut, and the end counts as without a primer.

A read with several amplicons has the category `several` where the
comparison packages count reads.

`amplicon_classifier.table.read_table()` reads the table back, read by
read, as the comparison packages do.

## The summary

`classifier_summary.json` contains everything the report shows:
`inputs`, `settings`, `references` (the reference of each segment, its
length, termini, adapted bases, amplicons and read identity),
`reference_choice`, `subtype` (`measured`, and for HA and NA in `genes`
the type, the reads by type and the next type; `segments`: the
reference of each segment and the subtype of its strain), `reads`,
`amplicons`, `ends` (by side, primer and class), `end_errors` (the
ends with a primer by side, primer, class and primer errors: at the
3′ end Uni13 and Uni12 apart), `primer_search`, `terminal_offsets`,
`internal_sites` (those listed), `internal_sites_unlisted` (the sites
and reads left out, and the limit), `internal_site_spans` (every site,
listed or not, as reference, side, primer, from, to: predictions-eval
reads it to tell which sites only flucut reports), `fragment_ends`, `deletions` (every cluster of at least `--min-junction-reads` reads with the same deletion, positions in bins of 10, the largest first), `cut_classes` (the amplicons by `cut_class`), `short_parts` (the parts too short, by reference, and the clusters of parts at the same interval; absent without a minimum length), `complete_amplicons`,
`coverage` (for each reference, the depth along it of each of flucut's
cover classes: `terminal±`, `internal_5p±`, `internal_3p±`,
`no_primer` for the fragments, `deletion`) and
`offtarget`.

`references.fasta` holds the references the reads were mapped to: the
comparison packages place flucut's and IRMA's positions on them.
