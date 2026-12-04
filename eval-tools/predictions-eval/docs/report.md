# Reading the report

`predictions_report.html` is one self-contained file. It begins with
whether flucut agrees with the mapping, then shows the sample measured
next to what flucut predicts, and keeps the tables of the comparison
folded below. What only the mapping shows is in the classifier's report,
linked from the top.

Conventions: **measured** is what the mapping shows; **flucut** (or
predicted) is what flucut reports without mapping. A state always has a
symbol: `✓` within the limit, `!` within the wider limit, `✕` outside,
`·` not judged (fewer than 20 cases, or nothing to compare). Every
percentage names what it is a share of.

## flucut and the mapping

**The verdicts.** Two lines of badges:

- *Subtype*: `✓ Subtype H5N1: confirmed by the mapping`,
  `✕ Subtype: flucut H5N1, mapping H5N8` or `· Subtype: cannot be told`,
  followed by the subtype of the mapping and of each IRMA run.
- *Checks*: how many checks are outside their limits, and which.

**Tiles**: the main checks at a glance.

**Subtype.** The subtype of the mapping is the H of the HA reference
the reads map to best and the N of the NA reference. For HA and NA the
table gives the type and the reference of the mapping, the reads behind
it (of the first 20,000 reads, those which map to references of that
type), the next type with its reads (a mixed sample, or a weak call),
the type and the reference of flucut, and the type IRMA assembled. With
fewer than 20 reads on HA or NA the subtype cannot be told. The other
segments are listed with the two references and the subtype of their
strains, as information: another reference for an internal gene is not
another subtype.

**Agreement by measure.** One line per check, with its limits:

| check | meaning |
|---|---|
| same origin | of the ends both call terminal or internal, those called the same |
| internal / terminal calls confirmed | of the ends flucut calls so, those the mapping calls so too |
| internally primed / terminal ends found | of the ends the mapping calls so, those flucut calls so too |
| position within 20 bases | of the ends located by both |
| primer bases left | of the internally primed ends flucut trimmed: these bases reach the consensus |
| same read origin | of the amplicons compared read by read, those in the same of the four origins |
| same number of amplicons in the read | of the reads written by flucut which map |
| depth, flucut / measured; difference per position | all segments together |

**Agreement by segment.** State (complete, partial, low depth, not
found), median and mean depth, measured and of flucut; then the ratio
of the two depths, their mean difference per position and their
correlation along the segment. A segment agrees when the state is the
same and the depth is within its limits.

## The sample, measured and by flucut

The cards of the classifier's report, with flucut beside them: the reads
by origin and the primers found as flucut counts them, the reads flucut
calls internally primed at each measured site, and on each segment
strip the numbers of flucut next to those measured and the coverage
flucut predicts below the measured one, on the same scale.

## All numbers

Folded at the start: the complete amplicons, measured and by flucut;
the comparison read by read (origin and position of the ends, the 3′
ends also split by the primer the mapping finds there, Uni13 or Uni12,
and the primers of the ends both call internal; bases removed, counts
of the run, amplicons in a read, read origin), the
sites only flucut reports, and the reads flucut did not write.

## Overview of several samples

`overview.html` (`predictions-eval-overview`) has one line per sample:
the verdict, the subtype (badge, flucut, mapping, IRMA), the segments
which agree, the measures and the checks, with cells tinted by their
limits. `overview.tsv` has the same values; its last columns are
`subtype_flucut`, `subtype_mapping`, `subtype_irma` and
`subtype_status` (`same`, `different`, `unknown`).


`--segment HA` adds `coverage_HA.html`: the strip of HA of each sample,
measured and as flucut predicts it, with a table of how well the two
depths agree.
