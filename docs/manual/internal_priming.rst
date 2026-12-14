Internal priming
================

The artefact
------------

.. figure:: figures/internal_priming.*
   :width: 100%

   The Uni12-like site of the HA of A/chicken/Cambodia/X0815302/2013
   (H5N1), NCBI KF918483.1, and the amplicon the primer starts there
   (``make_diagrams.py``).

The untailed Uni12 primer is twelve bases long, with a degenerate base.
A sequence similar enough to it can occur inside a segment: the primer
anneals there and starts an amplicon in the middle of the segment. The
reads of such an amplicon begin with the bases of the primer where the
template has others, so at that position the reads carry the primer's
sequence, not the segment's. If enough reads are primed at the same
site, the consensus shows the primer's base there: a variant which looks
real and is not. Such sites recur from run to run in a given set of
sequences, so the false variant is reproducible, which makes it easy to
mistake for a true one.

flucut calls such a place a *putative* internal priming site: it sees
reads that begin with the primer at a position inside a segment, but it
cannot verify that the primer annealed there (a read can also begin
there for another reason, such as a break of the template).

What flucut does about it
-------------------------

The primer bases of an internally primed read are at its end, like those
of any other read: removing every primer (the default, without
references) removes the artefact, without any reference. The site is still
covered by the reads of the complete amplicons, which carry the
template.

Reads with several amplicons
----------------------------

Some reads hold two or more amplicons, joined end to end: molecules
ligated to each other in the library preparation, or sequenced one after
the other without the read being split. The primer of an inner amplicon
is then inside the read, not at its end. If that amplicon was internally
primed, its primer bases would stay in the read and reach the consensus:
in a sample with few complete HA amplicons, such reads alone can be
enough to give AAA at the site.

flucut therefore splits these reads at their junctions, and trims each
part as a read of its own (:doc:`output`). A junction is accepted in two
cases:

- the end of an amplicon followed, within 100 bases, by the start of
  another: e.g. the reverse complement of Uni13, the adapters and
  barcodes, then Uni12. This needs no reference. The two matches may
  have at most two errors together: with more, two primer-like
  sequences next to each other are found by chance in ordinary reads.
  There must also be at least 32 bases outside the pair on each side,
  enough for an amplicon to be there: beside the primer of an end of
  the read, a terminus matches the flanking bases by chance. With
  references, the read is not cut if it runs through the pair (the
  bases before it and those after it lie next to each other in a
  reference);
- with references, a single primer inside the read at which the read
  stops following the segment: the bases on one side of it are located
  in a reference, and those on the other side neither continue that
  reference across the primer nor are found next to them. The read is
  cut on the outer side of the primer, tail included. It is not cut if
  a primer of the 3' end with fewer errors follows further out, within
  the window (``-w``, default 100 bases): a site of the segment that
  resembles a primer a few tens of bases before its 3' end is then left
  to the trimming of that end, which keeps the better primer.

The primers are searched inside a read by their conserved termini (12
and 13 bases), with the errors allowed in a primer (``-e``) but at most
two.

A read of a complete amplicon which runs through a primer-like site of
its segment is not cut: the segment continues on both sides of the site.
This is told by aligning the bases next to the site to the reference,
and not only by searching them in the references: in a sample far from
every reference, or in a noisy read, those bases are often not found at
all, which says nothing about where the read stops, while the alignment
still shows that they continue the segment. Near the end of a segment
only the bases that the reference has are aligned: a read that runs
through a site there to the end of the segment goes on with the primer
of that end and its tail, which no reference holds. A primer of the same end
found at both ends of a read (two amplicons joined without a primer
between them) is removed at both ends.

``summary.tsv`` reports the reads split (``split``); ``--chimeras keep``
turns the splitting off, ``--chimeras filter`` leaves such reads out. Without references (``-r off``) only the first kind
of junction is found.

Classification against references
---------------------------------

With reference sequences of the segments (``-r``, a FASTA file), flucut
also tells where each read started. The bases which follow the primer of
an end (the probe: ``--probe-len``, default 32 bases; for the right end,
the reverse complement of the bases before its primer) are located in
the references:

- at a terminus of a segment: a normal amplicon (tags ``ol``/``or``:
  ``terminal``). The probe must begin within ``--terminal-window`` bases
  (default 10) of the terminus of its reference, counted from the first
  base of the template: the base after the conserved terminus (12 bases
  at the 5' end, 13 at the 3' end; 9 and 10 in influenza B) found within
  the first (or last) 20 bases of each record with at most two errors,
  or the first (or last) base of a record which lacks it. A probe of a
  terminal end begins right there, give or take a base or two of read
  errors, while the putative internal priming sites lie from about 20 bases
  inside the segment on;
- at an interior position: internal priming (``internal``); the tags
  ``ml``/``mr`` give the reference and the position;
- not located: ``unknown``, unless the end is located from inside the
  read (below); also a 3' end placed inside the segment where the
  primer cannot prime (below).

Among equally good locations, the one at a terminus is taken: an
ambiguous read is never classified as internally primed.

**Ends located from inside the read.** The probe of an end is often not
located because the first bases after the primer differ from the
references: the sample differs there (e.g. the signal peptide of the
HA, a variable site), or the read has errors. The end then takes its
origin from where it lies according to the rest of the read:

#. probes further inside the read, every ``--probe-len`` bases, located
   on the reference of the other end of the read (or anywhere, if
   neither end is located); the end is then placed before the probe, if
   the bases between them continue the reference (at most 30% of them
   differ), or at the terminus, if they fit the terminus (at most 20%);
#. if that fails, or the bases between fit neither, its own probe where
   the other end of the read and the length of the template put it
   (within 20 bases plus 5% of the template), with up to 35% errors, or
   at the terminus, if it fits better there (a read with an internal
   deletion). It is searched in the reference of the other end and in the
   other references of the same segment and subtype which have both
   termini, where the place is as far from the terminus as in the first
   one: a sample can be closer to another reference at one end;
#. for a template at most twice as long as the probe, whose probe
   overlaps that of the other end, the other end and the length alone;
#. if neither end of the read is located, the template is anchored in
   the references as a whole: it is cut into pieces of 32 bases, the
   10-mers of each piece shared with a reference say where the template
   would begin, and if at least three pieces, and at least half of all
   its pieces, agree (within 16 bases plus 5% of the template), the
   probe of each end is searched there as in 2. A read of a subtype
   absent from the references (e.g. an H9 HA in an H5N1 sample, about
   60% identical to the H5 HA) shares only a few pieces with the
   reference of the sample, where the two are conserved, and is not
   anchored;
#. if the template is too short for three pieces (an amplicon primed
   inside a segment near its start, of a sample which differs much from
   every reference there), the probe of one end with a primer is
   searched at the terminus of each reference, where the primer of a
   complete amplicon puts it, and the probe of the other end where the
   first end and the length of the template put it, both with up to
   35% errors; the pair with the fewest errors in all is taken, of the
   two ways (the left end or the right end at its terminus). Two probes
   which agree with the length of the template, one of them at a
   terminus, leave little room for a chance match. A longer template
   which is not anchored is not located this way: the termini of a
   segment are conserved across subtypes, and its two end probes alone
   would place a read of another subtype on the reference of the
   sample.

Such an end has the origin of that position, but its whole primer is
removed, as at an end not located (its terminus is not kept).

**Matches which are not primers.** A match of a primer at an end is
dropped (the end has no primer) when:

- fewer than seven of its bases are in the read, the rest overhanging
  the end of the read, and the end is not terminal: so few bases fit a
  broken read end by chance; at an internal location, fewer than ten:
  those are most often a read which ends a few bases into a primer-like
  site of the genome (the bases inside are those of the conserved
  terminus, as the outer ones overhang);
- at an internal location, its conserved terminus has more errors than
  the terminus alone is allowed as a primer (two, with the default
  allowance of 20% of a primer): the tail of a tailed primer adds to
  the errors allowed in the whole match, but a stretch of the genome
  which differs from the terminus at three or four bases is not a
  primer;
- it is a primer-like site of the genome which the read runs on past:
  at an internal location, the first 4 or more of the bases after the
  match (of up to 12) continue the reference: with the match they
  differ from it (edit distance) by at most 25% of those bases, a share
  which allows for a sample that differs from the reference and for the
  errors of the read, plus the differences of the match alone, or its
  errors as a primer if fewer. A primer-like site agrees with the
  reference however much it differs from the primer, so its errors as a
  primer are no allowance for the bases after it. The bases after a
  real primer are its tail or an adapter, which differ at about three
  in four. The reference is the one the probe matched best
  and, for an end located by its own probe, each other reference of
  the same segment and subtype, at the place where the probe is found
  in it (within 30 bases of the same distance from the terminus, at
  most 25% errors): a sample can be closer to another reference at the
  site than to the one its probe matched best. That is the test at a 3'
  end. At a 5' end all the bases after the match (4 to 12) are compared
  at once: with the match they differ from the reference by at most its
  errors as a primer plus 25% of them;
- at a 3' end, the read runs on past the site after a few bases which
  are not the genome (an insertion of the sample, errors of the read):
  16 bases in a row after the match are found, with at most two
  differences, in the genome just beyond the place (within as many
  bases as the match and the bases after it, plus 20). The bases after
  a primer are its tail, an adapter or nothing, never the genome a few
  bases further on;
- at a 3' end, the read ends at a primer-like site and carries the
  bases of the genome there, not those of the primer: a primer which
  primed at the site writes its own bases over those of the genome. The
  read bases of the match aligned to the conserved terminus are
  compared (edit distance) with the terminus and with the genome beyond
  the place, in the reference the end is placed on, the place moved by
  up to two bases either way. A read closer to the genome by one
  difference or more has no primer there.

A read which ends at a primer-like site of the genome keeps its primer
when it is as close to the primer as to the genome, or closer to the
primer: where the genome is the primer, or differs from it only where
the read has errors, the read cannot tell a primer that anneals to the
site from one that overwrote the genome. Nor does one base decide where
the genome differs from the primer only in the length of a run of one
base (TTTT for TTT): nanopore reads get those lengths wrong too often.
Whether such an end is placed at the site is decided by the two tests
of the next paragraph.

**A read which shows the primer at the place.** An internal 3' end
keeps its place only if the read shows the primer there, by two tests:

- the whole primer: the whole conserved terminus of the primer is found
  in the read bases beside the place (as many bases as the terminus,
  plus two, and the first three bases of the probe) with at most two
  edits, the terminus bases cut off by the end of the read counted as
  edits. A few bases of a primer at the end of a read are found by
  chance in the genome of many places;
- the read against every reference: the read bases aligned to the
  terminus are compared, as above, with the genome at the place of the
  probe in every reference of the segment and subtype, not only the one
  the end is placed on: the sample often differs from that reference at
  the site and is closer to another one. The read must be strictly
  closer to the primer than to each of them; a tie, a run of one base
  included, does not show a primer.

When either test fails, the primer is kept and removed whole, and the
place of the end still places the read (its 5' end, its cut and its
junction do not change), but the end is not located: its origin is
``unknown``.

**A site the primer can prime.** A primer primes where its 3' end
anneals to the template. At an internal 3' end, the four bases of the
genome beyond the place must match the last four bases of the primer
(those next to the template) at three or more of them. The place of
the probe can be a few bases off, so it is first set where the first 8
bases of the probe align best, within 3 bases of it, and the genome is
compared there and up to two bases either way. Every reference of the
segment and subtype is tried, at the place where the probe is found
in it; one that matches is enough. A reference whose bases there
differ from those first 8 bases of the probe by more than one differs
from the sample beside the site and cannot tell: the end then stays
internal. When every reference tells and none matches, the read
carries a primer (it is closer to the primer than to the genome) but
no place of the references can be its site: the end is not located,
and its whole primer is removed.

**A junction next to the primer.** A read with an internal deletion can
keep only a few bases of the segment next to its primer, the rest of
its probe lying beyond the junction: the probe is then located inside
the segment, though the end was primed at the terminus. The flank at the
terminus is the longest start of the probe which agrees with the template
at the terminus of the same reference (one difference, and one more for
every eight bases), read from the primer inwards over up to twice the
probe length. If it has at least eight bases, the rest (the bases of the
read after the flank, as many as the probe has, and at least 12) is
found next to the place found (with at most 15%
errors: the far flank), and the flank differs from the reference there
by more than from the terminus (by a third of its bases, and at least
three: at a site of internal priming which looks like the terminus, the
flank is the site itself), and the read does not run on collinear with
the reference from the rest into the flank, the end is terminal; the read, whose ends
are then farther apart than it is long, is cut at its junction as any
read with an internal deletion.

The read runs on collinear with the reference when it continues the
reference contiguously from the rest into the flank over three bases or
more (an ungapped extension scoring +2 for a base which agrees and -4
for one which differs, shifted by up to three bases for an indel of the
read at a cost of 4 plus 2 per base), leaving fewer than eight bases of
the flank. At a site of internal priming which looks like the terminus,
the read is the site itself up to the primer, and only its last bases
differ from the reference (where the sample differs, or bases of the
primer); at a real junction the reference before the rest is unrelated
to the flank. For example, on one R10 sample this keeps about 250 ends at
recurrent internal sites of PB1, HA and M internal. Flanks shorter than
eight bases are not taken, even when they agree with the terminus base by
base: at putative internal sites they would make more ends terminal by mistake
than they find junctions.

The references are indexed by their k-mers (10-mers), so that the time
hardly depends on their number; a probe without a candidate is aligned
to all of them, unless the sample is mostly not influenza: if fewer than
20% of the probes of its first 2,000 reads are located by their k-mers
(at least 1,000 probes tried), the probes of the read ends without a
candidate are not aligned to the references (almost none would be
found, and the alignments would take most of the run time); the log says
so. ``--exhaustive-search`` aligns every probe to all of them, to check
the index.

With references, an end classified as internal (or whose origin cannot be
determined: cut when unsure) loses its whole primer, and only an end
confidently classified as terminal keeps its conserved terminus. With
``-r off`` the classification is not done and every primer is removed.

Internal priming at the 3' end
------------------------------

A primer can also anneal inside the segment at the other end of the
amplicon, its 3' end (the end of the Uni13-side primer, in the
orientation of the segment). The read then ends with the bases of that
primer where the template has others. Both primers do this: the
Uni13-side primer, and the Uni12-side primer annealing to the other
strand, which gives an amplicon with a Uni12-side primer at both ends.
As at the 5' end, the sites where it happens match the 3' end of the
primer, its last bases, while its 5' half differs from the template.

flucut classifies the 3' end as it classifies the 5' end: a primer
found there, its probe (the bases before it, read from it into the
template) located in the references, and not at a terminus. The primer
is the Uni13-side primer (tags ``fr``, ``or``, ``mr``) or, where there
is none, a Uni12-side primer facing the layout (tags ``ff``, ``of``,
``mf``). A read whose 3' end was internally primed, and whose 5' end was
not, has the category ``internal_3p``; one internally primed at both
ends is ``internal_5p`` (:ref:`reads-by-category`).

A read with a Uni12-side primer at both ends has no Uni13-side primer to
say which way it runs. If the probe of the primer at its start maps
backwards, towards the start of the reference at the last bases of the
segment, that primer is not a 5' primer: the read is of the minus
strand and starts at its 3' end. The facing primer is then its 5' end,
and if it is internal the read is ``internal_5p``. Only the category
changes; the bases removed are the same.

At the 3' end the bases directly beside the primer decide where the end
is. A read with an internal deletion can keep even fewer bases of the
segment beside its primer than the eight the junction rule above needs,
and the probe, which allows about six errors in its 32 bases, still
places the end at the far flank. The bases beside the primer of an end
primed inside the segment are the template at the place found; those of
a deletion read are the template at the terminus. flucut compares them
with both: the flank at the terminus is the start of the probe (at most
12 bases) whose alignment to the template from the terminus scores best,
each base 1 and each difference 3 less. If it has at least 4 bases and
at least two differences fewer from the terminus than from the template
at the place found, the end is terminal, and the read is cut at its
junction (a deletion read when 80 template bases or more are missing).
Deciding by which of the two fits better, by more than one difference,
keeps a true internal end with a sequencing error beside its primer.
One difference fewer is enough where the primer could hardly have
primed at the place found: where fewer than 4 of the 8 bases of the
genome beyond the place (the place moved by up to 3 bases either way)
are those beyond the terminus, that is the conserved terminus the
primer copies. A deletion read often keeps only four to ten bases of
the terminus, and the bases at its far breakpoint can be those of the
terminus but one; a true site of internal priming is a place the
primer anneals to. Otherwise the place stands. Bases that fit neither do not make
the end unlocated: the sample can differ from the built-in reference by
more than the errors of a read, so the bases of a true internal end may
not match the reference at its place.

The genome has places that look like the Uni12-side primer with one or
two differences. A read which ends at such a place, or a few bases
after it, is taken as primed there: a facing Uni12-side match is judged
as any other end.

The evidence is the primer, not where the read ends: a read that ends
inside a segment without a primer there is a broken molecule, not an
internally primed one, and an end whose probe was not located, and
which is not located from inside the read, stays ``unknown``. The trimming is the same as before the classification: the
whole primer is removed at an internally primed 3' end, as at any end
not confidently terminal, and a facing Uni12-side primer is always
removed whole.

A primer which annealed inside the segment is seen only at an end of a
read. Two amplicons joined at the site (one ending with the primer, the
next one starting with it) give a read which crosses the site with the
primer's bases inside it; unless the read is split there (see *Reads with
several amplicons* above), the read keeps those bases and is classified
by its own ends.

The built-in references
-----------------------

By default (no ``-r``) flucut classifies the reads against a **built-in
reference set**: complete segments of influenza A, each beginning and
ending with the conserved termini, so that a read end at a segment
terminus is recognised as such. It holds four references of the HA of
every subtype (H1 to H16), four of the NA of every subtype (N1 to N9)
and the other six segments of isolates of several subtypes (H1N1, H3N2,
H5N1, H5N8, H7N9, H9N2): the subtype of a sample is read from its HA
and NA, while the other segments differ little between subtypes. The
four references of a subtype are of different decades, hosts and
places, because the lineages of one subtype can lie decades apart and a
single record does not stand for all of them: with one reference per
subtype, a human H2N2 of 1957 is named H5, whose reference is closer to
it than a recent avian H2 (``benchmark/reference_choice/subtype_calls.py``).

These references alone are often 10–15% from the strains that circulate
now, and a 32-base probe that far from every reference is not placed:
its read end stays unknown. The set therefore also holds references of
the recent lineages of H1N1, H3N2 and H5N1, chosen by one rule
(``scripts/cover_recent_lineages.py``): the public segments of these
subtypes published since 2023 (some 800 to 1,100 per segment and
subtype, from NCBI) must lie within 3% of a reference of their segment,
and complete segments are added, the one covering the most records
first, until none covers any more. The records are listed in
``metadata/references.yaml``; to renew them, run the script again and
replace the groups ``published2023-*``. It is not shipped with the
program; it is downloaded from NCBI on the first run that needs it and
cached (under ``$XDG_CACHE_HOME/flucut`` or ``~/.cache/flucut``), so later
runs do not download it again. If it cannot be downloaded (no network, no
``curl``), flucut warns and runs without references.

Another set can be made the default without ``-r`` on every run: the key
``references`` of the configuration file
(``$XDG_CONFIG_HOME/flucut/config``, else ``~/.config/flucut/config``)
names a FASTA file to use instead of the built-in set, for instance one
built from the seed sequences of IRMA
(:doc:`irma`). ``-r <file>`` and ``-r off`` still override it.

Each barcode (a different sample) is classified against the references
of each segment closest to its reads: one, or a few as close. Each segment is chosen
by its own reads, so that a reassortant gets, for each segment, the
reference of the subtype that segment is closest to; a segment whose
reads do not single out a reference follows the clear ones. This matters
because the UTRs are conserved across subtypes (so a terminal read
matches the segment of any subtype) and the coding regions diverge (so
a read with a noisy start finds spurious interior matches); using only
the closest references of each segment avoids scattering the reads and inflating the
internal priming.

The choice is made from the first 2000 reads of the first file of the
barcode. Eight probes are taken along each read and located in the
references. A probe votes for the reference it is located in, unless a reference of
another segment or subtype matches it as well: such a probe tells
nothing, and does not vote. Several references of one segment and
subtype which match it equally well do not stop it from voting: it
still says which subtype it belongs to, and the match kept stands for
all of them.

In the HA and the NA the subtype is decided first, by the votes of all
the references of each subtype together, and then the reference within
it: the one with most votes. Counting the subtype first matters where a
subtype has several references, as its lineages share its votes, and a
single reference of another subtype would otherwise lead with fewer
votes than they have between them. The other six segments are not
counted by subtype: their sequence does not follow the subtype of the
isolate (segments are exchanged between viruses of different subtypes),
and a subtype with many references would gather the votes of all of
them and win over a single reference closer to the reads. There the
reference with most votes leads.

A segment is clear if its leader (the subtype with most votes in the
HA and the NA, the reference with most votes elsewhere) has at least 20
votes and at least 60% of the votes of the segment; its reference with
most votes is chosen. The other segments follow the clear ones where they can: a
segment with too few votes takes the reference of the subtype chosen in
most clear segments, and so does a segment without a clear lead, if
that reference has at least half the votes of the leading one. The HA
and the NA never follow: they make the subtype, which the other
segments do not tell (the internal genes of a reassortant are often
closest to references of another subtype, e.g. an H5N1 with internal
genes of low pathogenic viruses), so they are chosen by their own reads
only.
Otherwise a segment without a clear lead takes its leading reference
(in the HA and the NA, the one with most votes of the leading subtype),
and for a segment with too few votes the reads up to 20,000
are used as well; if it still has too few, it keeps all its references.

The references as close to the reads as the chosen one are kept with
it: those with at least half its votes (in the HA and the NA, of its
subtype); a segment with too few votes which follows the clear ones
keeps the references of their subtype. Where a reference was chosen, at
most six references are kept per segment: the chosen one and those with
most votes. A sample far from every reference of a segment (e.g. a
laboratory strain decades older than the references) splits its votes
among several of them, each close to its reads in other places, and its
probes are placed on any of them.
The kept references of a segment count as one segment: two probes of a
read on two of them are taken as one stretch of the segment when their
distance agrees (so the read is not split between them), the markers
are counted with the chosen reference (:doc:`markers`), and the row of
the segment in the reports sums the reads of all of them, on the
positions of the chosen reference.
The messages (``-v``) give the reference chosen for each segment, with
its votes, how it was chosen and how many references are kept with it, and how often the probes of one read
all vote for the same reference, with the number expected if each probe
voted on its own.

Reads of a second HA or NA subtype
----------------------------------

A segment whose votes are split between two references has two causes
which the votes alone do not separate: one virus lying between the two
references, whose reads each vote for both; or the reads of two viruses
in the sample, each voting for one. The probes of one read tell them
apart: in the second case the probes of a read agree with each other.

flucut looks at this in the HA and in the NA, while it chooses the
references (no further pass over the reads). The references of one
subtype are taken together (H5 for the HA of an H5N1 and of an H5N8
reference alike). A read with several voting probes in the HA is a read
of a subtype when all of them vote for that subtype. The subtype with
most votes is the *leading* one; the *second* subtype is the other one
whose reads exceed most the number expected by chance, that is, if each
probe voted independently of its read (a read with *k* voting probes
is then all for a subtype with the share *p* of the votes with
probability *p*\ :sup:`k`).

The report of a sample gives, for the HA and the NA, the leading and
the second subtype with their reads (:doc:`reports`), and so does the
JSON summary. A remark is made when the reads of the second subtype
exceed those expected by at least 2.5 reads (3 reads where none is
expected) and by at least 1% of the reads counted, e.g.::

   reads of a second HA subtype (H9): 14 of 56, 25.0%

The remark says what was observed. Reads of a second subtype can come
from a mixed infection, from a contamination of the sample, or from
barcode crosstalk between the samples of a run, and flucut cannot tell
these apart: look at the other samples of the run (do they have that
subtype?) and at the depth of the second subtype before concluding
anything.

A segment whose reads fit no reference
......................................

A read whose probes agree on no subtype is counted apart. Such reads
are many when no reference of the set is close to that segment: the
probes of one read then match here one subtype and there another, and
the subtype named for the segment rests on few reads. When they are
half or more of the reads counted (at least 20 of them), the report
and the JSON summary say so::

   no close NA reference: the probes of 111 of 154 reads agree on no
   subtype

This separates a divergent segment from a second virus: a second virus
gives reads which agree among themselves on another subtype, a distant
reference gives reads which agree on nothing. Where it appears, take
the subtype of that segment as provisional and, if it matters, add a
closer reference with ``-r``.

The remark does not appear for every distant reference, so its absence
does not mean that the reference is close.

How small a second virus it sees depends on the reads counted. flucut
counts the first 2000 reads, in which a virus at 1% has two or three
reads of the HA, so it is the number of reads counted which limits what
is seen, not the statistic: the smaller the share and the fewer the
reads, the less often a second subtype is remarked, and where the NA
has few reads counted only a second NA subtype at a larger share is
seen. A sample with a single subtype is not remarked. The shares and
depths at which a second subtype is reliably remarked were measured on
simulated reads of genomes outside the built-in set and of mixes of two
of them, at several error rates (the evaluation ``studies/subtype_reads``).

Reads of the subtypes of neighbouring samples reach a sample by barcode
crosstalk, a few reads at most. The threshold of 3 reads lies above that
background; the remark itself still does not say where its reads come
from.

What it does not see:

- two viruses of the same subtype: the reads are counted by subtype;
- the other six segments: their references differ too little between
  subtypes, so the probes of a read of one virus are already divided
  among them. They are not reported;
- anything beyond the reads counted: the first 2000 reads of the first
  file of the sample (up to 20,000 if a segment has too few votes), so
  that a file with few reads of the HA or of the NA says little;
- samples classified against references of one subtype only (``-r``
  with one reference per segment): there is nothing to count.

The numbers are reported only; they do not change the references
chosen.

For a run of one segment alone (e.g. an HA amplicon), ``--segment``
does the same for the segments: the read ends are classified against
the references of that segment only (``--segment HA``), which is faster
and places no read end in another segment by a chance match. On reads
of the whole genome it must not be used, as the ends of the other
segments are then not located (:doc:`cli_reference`).

``-r <file>`` uses your own references instead of the built-in set (e.g.
the exact segments of the run's isolate), and ``-r off`` turns references
off. ``scripts/fetch_references.py`` downloads segment references from
NCBI, with their provenance.

The references must be **complete segments, with the untranslated
regions (UTRs)**, not coding sequences (CDS). A read is located by the
sequence just after its 5' primer, which in a full segment is the 5'
UTR; a CDS reference (starting at the ATG, ending at the stop codon)
does not contain it, so the 5' terminal reads cannot be located and only
the internally primed reads, whose probe falls inside the ORF, map —
which would make the classification and the coverage plot misleading.
flucut warns when the references look like coding sequences
(:doc:`troubleshooting`); a complete segment begins with the conserved
terminus (``AGCRAAAGCAGG``), not with ``ATG``.

The length check
----------------

The complete amplicons of a segment (both primers found) have the length
of the segment. Internal priming, or a deletion (e.g. in the defective
interfering RNAs of the polymerase segments), shows as a group of
shorter amplicons. flucut writes their lengths to ``lengths.tsv``
(:doc:`output`):

- with references, for each reference the amplicons shorter than 90% of
  its length are counted (``short_complete`` in ``summary.tsv``) and
  reported, with the length where most of them are. The reference
  length is the measure, not the most frequent length, as the
  internally primed amplicons can be the majority;
- without references, the peaks of the lengths are listed.

For example, an amplicon primed at a putative internal site has the length from
that site to the end of the segment.

Design notes
------------

This part is for readers who want to know why internal priming is
handled as it is. The problem is one of influenza A; influenza B raises
a different form of it, described below.

The case of HA2 I6K (HA0 I351K)
...............................

In H5N1 sequences obtained with the universal primers, the HA segment
carried an isoleucine to lysine change, HA2 I6K (HA0 I351K): residue 6 of
HA2, at the start of the fusion peptide. The HA0 number is counted on the
precursor from the initiator methionine (352 in the sequences whose cleavage site,
just upstream, is one residue longer). The motif read

.. code-block:: text

   GLFGAKA   instead of   GLFGAIA

with the codon ``AAA`` instead of ``ATA`` (nucleotides 1051-1053 of the
coding sequence, where the residue is 351). The cause is a region inside
HA similar enough to the Uni12 primer for it to anneal there. The
primer carries its own ``AAA`` into the reads, overwriting the ``ATA`` of
the template: a single base changes, and the codon changes from
isoleucine to lysine. The artefact is reproducible, because the site is
the same in every run, and it survives into the public databases.

The cost of removing every primer
.................................

Removing the primer from every read removes the artefact without any
reference, because a read started at a putative internal site looks exactly like
a read of a real amplicon: the primer-derived bases are at its end. The
cost is the termini: the consensus lacks the 12 and 13 bases under the
primers. Nothing measured is lost, since in a normal amplicon those
bases come from the primer and not from the sample, and with the
degenerate Uni12 primer they can even be the base of the other primer
variant. They lie outside the coding sequences.

When complete termini are needed, giving the references keeps them. The
bases which follow the primer (the probe) are located in the
references: at a segment end the read is a normal amplicon and the
primer bases are kept; at an interior position they are the artefact and
only that prefix (or suffix) is removed, the rest of the read being
genuine template; a read which is not located is not changed beyond the
tail and is counted as unclassified, so that a reference set which does
not fit the run shows in the report. Among equally good locations the
one at a terminus wins, so that an ambiguous read is kept intact rather
than trimmed. In this mode the references are required: without them
flucut does not run, rather than keep the artefact.

The 3' end
..........

Where the reads which span a 3' internal site outnumber those which end
at it, the primer's bases do not change a consensus column there. At a
lower depth, or where an amplicon drops out, they would decide the
column. How often the 3' class occurs, and whether internal priming
happens outside HA, is measured on the data and not assumed; the
measurements are in ``results/studies/three_prime_internal_priming/`` and
``results/studies/residue_calls_by_trimming/``, described in
``manuscript-preparatory-work/study-result-summaries/internal_priming_beyond_ha.md`` of the project.

Influenza B: the primer of another segment
..........................................

The conserved termini of influenza B are 9 and 10 bases, too short for a
specific primer, so each primer of the IBV-GA2 cocktail reaches five or
eight bases further in, into untranslated bases which only a few
segments share; the cocktail is six pairs for the eight segments. The
bases such a primer writes into a read are therefore the template only
at an end of a segment it was designed for. At an end of any other
segment they are the primer's own sequence, exactly as at an internally
primed end, and are removed: flucut keeps the bases of a primer at an
end only where the read was located in a segment that primer binds.

Keeping only the 9 or 10 universal bases there is not possible: the
bases which differ between the segments lie between the template and the
universal terminus, so what is kept at an end is either the whole
stretch of segment sequence under the primer or none of it. Whether
influenza B also has a putative internal priming site of the kind the HA of
influenza A has is not known: its primers are longer and tailed, so a
chance match inside a segment is far less likely.

Why a primer is searched only near the ends of a read
.....................................................

A match deep inside a read is not the primer which started the
amplicon, and trimming there would remove real template, which is the
opposite error. The primer of an end is therefore accepted only within a
window of that end of the read (``AMPLICON_DEFAULT_WINDOW``,
overridable). The unit tests show both sides of this: with the window, a
read whose only primer match is deep inside it is not trimmed at all;
without it, the same read loses everything before that match.

Detection and reporting
.......................

Removing the artefact is not enough: the point is also to show that it
happened, and how often. flucut reports it in three layers.

1. **Internal matches.** The matches of a primer between the two end
   primers are collected (``amplicon_t.internal``), with their
   position, which primer matched and how many errors. These are the
   sites at which the primer can anneal, and the junctions of chimeras
   and of reads containing several amplicons. They are counted, never
   trimmed. A run in which the Uni12 primer matches inside many reads is
   a run in which internal priming is likely.
2. **Start contexts** (planned). After trimming, the bases which follow
   the removed 5' primer are the first bases of whatever the amplicon
   started at. Reads of real amplicons start at one of sixteen places
   (eight segments, two ends); internally primed reads start somewhere
   else, always at the same place, so they form their own group.
   Grouping the reads of a run by the first k bases after the trimmed
   primer and ranking the groups would separate the real starts from the
   internal ones without any reference sequence.
3. **Against references.** Each read start is classified as terminal,
   internal or unclassified against the segment references. This is the
   measure that decides the trimming; the report gives, per segment and
   per position, the number of internally primed reads.

Measuring the effect of a trimmer
.................................

The measure which matters is not only how many primer bases are left in
the reads, but whether the artefact reaches the consensus. A comparison
of trimmers should therefore report, for each tool, the primer bases
left at the ends of the reads, the template bases wrongly removed, the
reads lost, and **the bases of the consensus which come from a primer**,
at the termini and at putative internal priming sites, with the IRMA consensus of
the trimmed reads compared with the truth. A tool which trims only what
it recognises as an adapter at the very start of a read, or which trims
by sequence difference instead of by position, can leave the internal
artefact in place while looking perfect on the terminal measures. The
comparison of trimmers is in ``results/studies/trimming_comparison/``.
