# Internal priming

This is the problem flucut is built around. It is described here in one
place, because it drives the default settings, the reports and the
benchmark. It is a problem of influenza A; what influenza B does
instead is at the end.

## The artefact

The universal primers of the influenza A multisegment RT-PCR bind the
conserved termini of the segments. The Uni12 primer, in the form used
without a tail, is only the twelve bases of the conserved terminus, with
a degenerate position:

    AGCRAAAGCAGG

Twelve bases, one of them degenerate, are short enough to occur, or
nearly occur, by chance inside a segment of one or two thousand bases.
The primer then anneals there and starts an amplicon in the middle of
the segment. The reads of that amplicon begin with the bases of the
primer; at that position those bases are not the template. They are read
as if they were sequence, and if enough reads carry them, they become
the consensus.

The result is a variant which looks real and is not. It is reproducible,
because the site is the same in every run, and it survives into the
public databases.

### The case which motivated flucut

In the H5N1 sequences of the Virology Unit of the Institut Pasteur du
Cambodge, the HA segment carried an isoleucine to lysine change, I351K:
residue 6 of HA2, at the start of the fusion peptide. The number is
counted on the HA0 precursor from the initiator methionine (352 in the
sequences whose cleavage site, just upstream, is one residue longer).
The motif read

    GLFGAKA   instead of   GLFGAIA

with the codon `AAA` instead of `ATA` (nucleotides 1051-1053 of the
coding sequence, where the residue is 351). Of 787 HA sequences checked,
140 carried the wrong form.

The cause is a region inside HA which is similar enough to the Uni12
primer for it to anneal there. The primer carries its own `AAA` into the
reads, overwriting the `ATA` of the template; a single base changes, and
the codon changes from isoleucine to lysine.

### At the 3' end

The same happens at the other end of an amplicon, its 3' end. A primer
anneals inside the segment where its last bases match the template and
its 5' half does not, and the reads of that amplicon end with the bases
of the primer. Both primers do it: the Uni13 primer, whose tail does not
make it specific, since only its 3' end has to anneal, and the Uni12
primer annealing to the other strand, which gives an amplicon with a
Uni12 primer at both ends. On 104 in-house nanopore samples the internal
3' sites held 62,420 mapped reads; none of them changed a consensus
column there, because the reads which span each site outnumber those
which end at it. At a lower depth, or where an amplicon drops out, the
primer's bases would decide the column.

## What flucut does about it

### The default: every primer is removed

A read started at an internal site looks exactly like a read of a real
amplicon: the primer-derived bases are at the end of the read. Removing
the primer from every read therefore removes the artefact, without any
reference: the internal site is still covered by the reads of the
full-length amplicons, which carry the template there.

The cost is the termini: the consensus lacks the 12 and 13 bases under
the primers. Nothing measured is lost: in a normal amplicon those bases
come from the primer, not from the sample, and with the degenerate Uni12
primer they can even be the base of the other primer variant. They lie
outside the coding sequences.

### Keeping the termini: a decision per read

When complete termini are needed, giving the references (`-r`) keeps
them, and then tells the internally primed reads apart, as for them the
primer bases are the artefact. This mode requires the references of the
segments (`src/seq/references/reference.h`). The bases which follow the
primer (the probe) are located in the references:

- at the start (or, for the other primer, the end) of a segment: a
  normal amplicon. The primer bases are the conserved terminus of the
  segment and are kept; only a tail added by the protocol is removed.
  The consensus keeps complete ends.
- at an interior position: internal priming. The primer bases are not
  the template there; that prefix (or, at the 3' end, suffix), and only
  it, is removed. The rest of the read is genuine template from the
  interior of the segment and is kept.
- not located (subtype absent from the references, probe too short): the
  read is not changed beyond the tail, and is counted as unclassified, so
  that a reference set which does not fit the run shows in the report.

Among equally good locations, the one at a terminus wins: an ambiguous
read is kept intact rather than trimmed.

Both ends of a read are classified this way, and each gives the read's
category when it was internally primed: `internal_5p` for the 5' end,
`internal_3p` for the 3' end when the 5' end was not
(`src/analysis/read-cover.h`). At the 3' end the primer can be the Uni13
primer or a Uni12 primer facing the layout (`amplicon_t.facing`). The
evidence is always a primer and its probe, never where the read ends:
a read that ends inside a segment without a primer there is a broken
molecule.

In this mode the references are required: without them flucut does
not run, rather than keep the artefact. `scripts/fetch_references.py`
downloads them from NCBI, with their provenance. With the default
trimming the references are optional, and only measure internal
priming. The same classification runs on both ends and against
all eight segments, so whether internal priming happens outside HA, or
with the Uni13 primer, is measured on the data rather than assumed.

### Influenza B: the primer of another segment

The primers of influenza B raise a different form of the same problem.
Its conserved termini are 9 and 10 bases, too short for a specific
primer, so each primer of the IBV-GA2 cocktail reaches five or eight
bases further in, into untranslated bases which only a few segments
share; the cocktail is six pairs for the eight segments.

The bases such a primer writes into a read are therefore the template
only at an end of a segment it was designed for. At an end of any other
segment they are the primer's own sequence, exactly as at an internally
primed end, and are removed: flucut keeps the bases of a primer at an
end only where the read was located in a segment that primer binds.

Keeping only the 9 or 10 universal bases there is not possible: the
bases which differ between the segments lie between the template and
the universal terminus, so what is kept at an end is either the whole
stretch of segment sequence under the primer or none of it.

Whether influenza B also has an internal priming site of the kind the
HA of influenza A has is not known: its primers are longer and tailed,
so a chance match inside a segment is far less likely. flucut measures
it the same way, from the data.

### A primer is only searched near the ends of a read

A match deep inside a read is not the primer which started the amplicon.
Trimming there would remove real template, which is the opposite error.
The primer of an end is therefore accepted only within a window of that
end of the read (`AMPLICON_DEFAULT_WINDOW`, overridable).

The unit tests show both sides of this: with the window, a read whose
only primer match is deep inside it is not trimmed at all; without it,
the same read loses everything before that match.

### Detection and reporting

Removing the artefact is not enough: the point is also to show that it
happened, and how often. flucut reports it in three layers; the first and the
third are implemented in the analysis of a read, the counting and the
reports are being written.

1. **Internal matches** (implemented). The matches of a primer between
   the two end primers are collected (`amplicon_t.internal`), with their
   position, which primer matched and how many errors. These are the
   sites at which the primer can anneal, and the junctions of chimeras
   and of reads containing several amplicons. They are counted, never
   trimmed. A run in which the Uni12 primer matches inside many reads is
   a run in which internal priming is likely.

2. **Start contexts** (planned). After trimming, the bases which follow
   the removed 5' primer are the first bases of whatever the amplicon
   started at. Reads of real amplicons start at one of sixteen places
   (eight segments, two ends). Internally primed reads start somewhere
   else, and always at the same place, so they form their own group.
   Grouping the reads of a run by the first k bases after the trimmed
   primer, and ranking the groups, therefore separates the real starts
   from the internal ones without needing any reference sequence. The
   report names the unexpected groups and gives their sequence and their
   share of the reads, which is the number to put in a paper.

3. **Against references** (implemented). Each read start is
   classified as terminal, internal or unclassified against the segment
   references (see above). This is the measure that decides the
   trimming; the report gives, per segment and per position, the number
   of internally primed reads.

## Consequences for the benchmark

The measure which matters is not only how many primer bases are left in
the reads, but whether the artefact reaches the consensus. The benchmark
therefore reports, for each tool:

- the primer bases left at the ends of the reads;
- the template bases wrongly removed;
- **the bases of the consensus which come from a primer**, at the
  termini and at internal priming sites, with the IRMA consensus of the
  trimmed reads compared with the truth;
- the reads lost.

A tool which trims only what it recognises as an adapter at the very
start of a read, or which trims by sequence difference instead of by
position, can leave the internal artefact in place while looking
perfect on the terminal measures. That is the comparison which decides
whether flucut is worth using.
