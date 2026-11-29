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

What flucut does about it
-------------------------

The primer bases of an internally primed read are at its end, like those
of any other read: removing every primer (the default, without
references) removes the artefact, without any reference. The site is still
covered by the reads of the complete amplicons, which carry the
template.

In the benchmark (:doc:`performance`), the untrimmed simulated reads give
AAA at the site in the IRMA consensus, and the reads trimmed by flucut
give ATA, the truth.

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
  cut on the outer side of the primer, tail included.

The primers are searched inside a read by their conserved termini (12
and 13 bases), with the errors allowed in a primer (``-e``) but at most
two.

A read of a complete amplicon which runs through a primer-like site of
its segment is not cut: the segment continues on both sides of the site.
This is told by aligning the bases next to the site to the reference,
and not only by searching them in the references: in a sample far from
every reference, or in a noisy read, those bases are often not found at
all, which says nothing about where the read stops, while the alignment
still shows that they continue the segment. A primer of the same end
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

- at a terminus of a segment (within ``--terminal-window`` bases of it,
  default 60, as references often lack some bases of the termini;
  counted from the first base of the record, which on a record with the
  conserved terminus puts a normal probe 12 or 13 bases in): a normal
  amplicon (tags ``ol``/``or``: ``terminal``);
- at an interior position: internal priming (``internal``); the tags
  ``ml``/``mr`` give the reference and the position;
- not located (no reference of the subtype, a probe too short):
  ``unknown``.

Among equally good locations, the one at a terminus is taken: an
ambiguous read is never classified as internally primed.

The references are indexed by their k-mers (10-mers), so that the time
hardly depends on their number; a probe without a candidate is aligned
to all of them. ``--exhaustive-search`` aligns every probe to all of
them, to check the index (the outputs were identical in the benchmark).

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

The evidence is the primer, not where the read ends: a read that ends
inside a segment without a primer there is a broken molecule, not an
internally primed one, and an end whose probe was not located stays
``unknown``. The trimming is the same as before the classification: the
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
it than a recent avian H2 (``benchmark/reference_choice/subtype_calls.py``). It is not shipped with the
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

Each barcode (a different sample) is classified against one reference
of each segment: the one closest to its reads. Each segment is chosen
by its own reads, so that a reassortant gets, for each segment, the
reference of the subtype that segment is closest to; a segment whose
reads do not single out a reference follows the clear ones. This matters
because the UTRs are conserved across subtypes (so a terminal read
matches the segment of any subtype) and the coding regions diverge (so
a read with a noisy start finds spurious interior matches); using one
reference per segment avoids scattering the reads and inflating the
internal priming.

The choice is made from the first 2000 reads of the first file of the
barcode. Eight probes are taken along each read and located in the
references. A probe votes for the reference it is located in, unless a reference of
another segment or subtype matches it as well: such a probe tells
nothing, and does not vote. Several references of one segment and
subtype which match it equally well do not stop it from voting: it
still says which subtype it belongs to, and the match kept stands for
all of them.

The subtype of a segment is decided first, by the votes of all its
references of each subtype together, and then the reference within it:
the one with most votes. Counting the subtype first matters where a
subtype has several references, as its lineages share its votes, and a
single reference of another subtype would otherwise lead with fewer
votes than they have between them.

A segment is clear if the subtype with most votes has at least 20 votes
and at least 60% of the votes of the segment; its reference with most
votes is chosen. The other segments follow the clear ones where they can: a
segment with too few votes takes the reference of the subtype chosen in
most clear segments, and so does a segment without a clear lead, if
that reference has at least half the votes of the leading one. The HA
and the NA never follow: they make the subtype, which the other
segments do not tell (the internal genes of a reassortant are often
closest to references of another subtype, e.g. an H5N1 with internal
genes of low pathogenic viruses), so they are chosen by their own reads
only.
Otherwise a segment without a clear lead takes the reference with most
votes of its leading subtype (common for the internal genes, which
differ little between subtypes), and for a segment with too few votes the reads up to 20,000
are used as well; if it still has too few, it keeps all its references.
The messages (``-v``) give the reference chosen for each segment, with
its votes and how it was chosen, and how often the probes of one read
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

How small a second virus it sees was measured on simulated reads of 17
genomes outside the built-in set and of mixes of two of them, at mean
error rates of 4, 8 and 12% (the evaluation ``studies/subtype_reads``):

- no sample with one subtype in the gene was remarked, in 528 samples
  for the HA and 648 for the NA; such a sample had at most 1 read of
  another subtype among about 240 counted (up to 7 among 2700,
  where 20,000 reads are counted);
- a second subtype making 5% or more of the reads was remarked in every
  sample of 3200 reads or more, in the HA and in the NA alike; one
  making 2% in about three samples of four, and one making 1% in about
  one of three. flucut counts the first 2000 reads, in which a virus at
  1% has two or three reads of the HA, so it is the number of reads
  counted which limits what is seen, not the statistic;
- in a sample of 800 reads, 5% was remarked in 44 of 48 samples for the
  HA and 2% in none;
- where the NA has few reads (25 counted), only a second NA subtype at
  10% or more is seen, and that in half of the samples.

In 104 sequenced samples of 37 Nanopore runs, almost all H5N1, 10 were
remarked, and 48 had at least one read of a second HA or NA subtype:
mostly H9 and N2, the subtype of other samples of the same runs. In two
runs looked at whole, the samples carried now and then 1 or 2 reads of
the subtypes of their neighbours (0.4 to 0.7% of the reads counted),
which is what barcode crosstalk gives, and four samples were remarked.
The threshold of 3 reads lies above that background; the remark itself
still does not say where its reads come from.

What it does not see:

- two viruses of the same subtype (two H5N1 of one clade gave no remark
  at any fraction);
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
does not contain it, so the full-length reads cannot be located and only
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

In the benchmark, 209 of the 340 complete HA amplicons were reported as
short, most at 670-679 bases: the length from the internal site to the
end of the segment.
