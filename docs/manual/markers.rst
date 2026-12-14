Markers
=======

What they are
-------------

A few positions of the influenza proteins are worth knowing before
anything is assembled: the residues that decide whether a virus binds
the receptors of birds or of humans, whether its polymerase works in a
mammalian host, and whether it still responds to the antivirals. flucut
reads those positions straight from the reads, as it reads the
haemagglutinin cleavage site, and reports what the reads carry at each
of them.

The report is a distribution, not a call. For each marker you get the
residue, the number of reads it was read from, and the share of those
reads carrying each value. A residue present in only a part of the
sample is therefore visible as such: a consensus would round it away,
and with it the first sign that a part of the virus population has
changed.

What flucut reads
-----------------

The markers are a panel of sites and regions of surveillance interest.
The panel is selective and versioned (``version`` in
``metadata/markers.yaml``, shown in the JSON summary as
``marker_panel_version`` and in the HTML report): it lists positions
whose phenotype is established and that have a short conserved peptide
beside them. It is not a comprehensive list of the positions of
interest and not a risk-assessment tool. What a residue means depends on
the subtype, the lineage and the host, so a value is a site to inspect,
not a verdict on a virus.

.. list-table::
   :header-rows: 1
   :widths: 14 8 16 24 38

   * - marker
     - protein
     - positions
     - numbering
     - what the residue means
   * - ``PB2-627``
     - PB2
     - 627
     - PB2, from the initiator methionine
     - lysine replicates in mammalian cells at their temperature;
       glutamate is the avian residue
   * - ``PB2-631``
     - PB2
     - 631
     - PB2, from the initiator methionine
     - leucine is carried by the H5N1 viruses of cattle and raises the
       activity of the polymerase in mammalian cells; methionine is the
       usual residue
   * - ``PB2-701``
     - PB2
     - 701
     - PB2, from the initiator methionine
     - asparagine adapts the polymerase to mammals, as 627K does and
       without it
   * - ``PA-38``
     - PA
     - 38
     - PA, from the initiator methionine
     - threonine lowers the susceptibility to baloxavir
   * - ``NA-275``
     - NA
     - 275
     - N1 numbering (274 in N2 numbering)
     - tyrosine lowers the susceptibility to oseltamivir in the N1
       neuraminidases
   * - ``HA-226-228``
     - HA
     - 226, 227, 228
     - H3 numbering of the mature HA1
     - leucine at 226 with serine at 228 binds the receptors of the
       human airway; glutamine with glycine binds the avian ones
   * - ``M2-31``
     - M2
     - 31
     - M2, from the initiator methionine
     - asparagine resists amantadine and rimantadine, and is the
       residue of most viruses now circulating
   * - ``NA-stalk``
     - NA
     - the stalk, residues 36 to 90
     - bases from the start of NA to its conserved HxNxT peptide
     - a shorter stretch is a deletion in the stalk, which
       poultry-adapted viruses carry
   * - ``NS1-tail``
     - NS1
     - the C-terminus
     - the residues before the stop codon
     - the last four residues are the PDZ-binding motif, and a stop
       before them is the truncated C-terminus of the viruses
       circulating in humans
   * - ``PB1-F2``
     - PB1-F2
     - the whole reading frame
     - codons of PB1-F2
     - a frame of 87 to 90 codons encodes the whole protein; a stop
       codon early in it leaves a fragment

These are markers of influenza A. No anchor of the table is found in the
influenza B references, so an influenza B sample reports no marker
rather than a wrong one.

What is not in the table, and will not be: clades, genotypes and
lineages. They are defined by nomenclatures which are revised, and a
table compiled into a program cannot follow them; a program which named
a clade would be wrong a year later without anything in it having
changed. A marker is listed only when its evidence is settled and when
a short conserved peptide lies directly beside it, so that the position
can be found in the sequence itself.

How flucut finds them
---------------------

Not by counting residues from the start of a protein. The position of a
residue depends on what it is counted on: the haemagglutinin is numbered
on its precursor, on the mature protein or on the structure of H3, the
neuraminidase of N1 and of N2 differ by one at the oseltamivir position,
and a virus whose stalk is shorter has every residue after it shifted.
In the reference set flucut ships, the residue equivalent to H275 of N1
sits at position 272, 274 or 275 of the reference depending on the
length of its stalk.

Instead, each position is found by its **anchor**: the bases of the
reference which encode a short conserved peptide directly beside it. The
anchor is searched in each read, in both orientations and with errors
allowed, and the residues beside the match are read as the read carries
them. Because the anchor is directly beside the position, an insertion
or a deletion elsewhere in the read cannot shift what is read out of
frame, and a virus whose numbering is shifted still gives the right
residue.

An anchor is used for a reference only when the peptide occurs exactly
once in it and the bases of the anchor are found nowhere else in it
within the errors a read is searched with. Both are checked when a run
starts; a reference which fails either is named at ``--debug``.

When the reference chosen for a segment has no anchor for a marker, and
neither has any other reference kept for that segment, flucut reads the
marker with the anchor, and its positions, of another reference of the
same segment and the same influenza type (A or B): the one with the most
votes in the choice of the references. A read placed on a reference
without the anchor is then searched with that anchor, as a read not
located. A reference of influenza B never takes the anchor of an
influenza A reference this way.

Finding the anchor is not enough: the bases beside it have to be the
bases of that position. A marker is therefore read only from a stretch
of a read which follows its reference — within the part flucut keeps,
which is the part it judges to be the template, clear of the junction
of an internal deletion and of any primer, and at a place the read
actually covers. The bases flucut removes are the whole primer at an
internally primed end, and reading over them reads the primer: the
conserved terminus ``AGCAAAAGCAGG`` ends in ``AAA``, a lysine, so a
marker whose window is the codon before its anchor would read K on
every read primed just before it.

A read must also carry the anchor itself. The residues it has where the
anchor matched are compared with those of the reference, and a read
which shares none of them gives no value: either it has an insertion or
a deletion there, so the match is read a base out of frame, or the
match is not of the anchor at all. Either way what lies beside it is
not the position the marker names. The comparison is made read by read,
so the reads of the same sample which do carry the anchor still give
their value, and the residues of the refused reads are still counted
and shown in the report.

``NA-stalk`` is not a residue but a length, and is read between two
anchors: its value is the bases from the match of the first anchor to
the match of the second one, in the read which carries both.

The second anchor is searched as the first one is. A read which does
not carry it within the errors allowed is searched once more where the
reference puts it: between three quarters and five quarters of the
distance the two anchors have in the reference, counted from the match
of the first one, and there a third of the bases of the anchor may
differ. A virus whose own peptide differs from that of every reference
in six or seven of the 24 bases is read that way, with the thousands of
reads which span its stalk. The place is what tells such a match from a
chance one, so no other part of the read is searched with those errors;
and the window is wide enough for the deletions a stalk carries — 60
bases of the 429 of the reference, in the neuraminidase of
poultry-adapted viruses — together with the indels of a long read.

How much to trust a value
-------------------------

Each marker comes with three numbers and a verdict.

**reads**
   How many reads the value was read from. The markers in the middle of
   a segment are read from fewer reads than those near its ends,
   especially in a sample full of defective genomes, which keep the two
   ends and lose the middle.

**support**
   The share of those reads carrying the value reported.

**anchor support**
   The share of the same reads agreeing on the residues where the anchor
   matched. The anchor is conserved, so this says how much the reads of
   this sample agree where nothing is difficult — the floor below which
   a value carried by few reads cannot be told from the errors of the
   reads.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - verdict
     - meaning
   * - ``firm``
     - at least 60% of the reads agree on the value, and they agree at
       the anchor
   * - ``confirm``
     - the value is the majority, but too few reads agree for it to
       stand alone
   * - ``unresolved``
     - fewer than 35% of the reads agree on any value: none is reported
   * - ``too few reads``
     - fewer than 20 reads

A value carried by at least a tenth of the reads and by at least 3
reads counts as one the sample holds. Where there is more than one, the
sample holds a mixture, and the report shows each value with its share.
Below a tenth a value is not told from the disagreement the reads
already show at the anchor, where nothing is difficult, and on the
reads of the older Nanopore chemistry that disagreement is of that size.

This is where reading the reads differs from reading a consensus. A
residue carried by a tenth of the reads or more can be missing from the
consensus of the same reads: a sample which holds two M segments, one of
which carries the amantadine residue M2 31N, shows only the other in its
consensus.

``PB1-F2`` and ``NA-stalk`` are read over far more than one codon, so
one indel anywhere in the window changes what is read. On Nanopore
reads they are often ``unresolved``, or read from too few reads; on
Illumina reads, whose indel rate is far lower, they are not. They are
reported that way rather than left out.

The verdict is about the value, not about the virus: ``firm`` means the
reads agree, not that the sample holds one virus.

Reading the report
------------------

In the HTML report and in the dashboard, each sample has a **Markers**
card: one row per marker, with the value the reads carry, the value of
the reference, the share of the reads agreeing and the verdict. A badge
marks a value worth a look. Where the reads carry more than one value at
a marker, the values and their shares are listed under *the markers at
which the reads carry more than one value*, and the table *what each
marker is* gives the positions, the numbering convention and the
meaning.

The table of a segment across the samples has a **markers** column, so
that a run can be scanned for the samples whose residues differ.

In ``summary.tsv`` there is a column per marker, named after it
(``pb2_627``, ``ha_226_228``, ...), holding the value only where the
reads support one, and a column ``markers_attention`` naming the markers
of that sample which deserve a look. The full detail, with the share of
the reads carrying each value, is in the ``markers`` array of
``flucut_summary.json``.

A sample whose reads carry a residue worth a look is flagged with it, so
that it is seen in the run overview and not only in the sample. The
residues flagged are 627K, 701N, 38T, 275Y, 226L, 228S and a stalk
shorter than the one of the reference. M2 31N is reported but not
flagged: nearly every virus now circulating carries it, so the remark
would be on every sample.

What this is not
----------------

A marker is a residue read from the reads, nothing more.

* It is not a phenotype. A residue associated with resistance in the
  literature is reported as that residue, not as resistance; a
  susceptibility result needs a susceptibility assay.
* It is not a clade, a genotype or a lineage.
* It does not replace a consensus: a marker is a handful of positions
  read early, and the rest of the segment still has to be assembled.

Why there is no clade, and what to run instead
----------------------------------------------

If you see the marker residues and the cleavage site in the report, the
next question is usually where the clade is. It is not there, and it is
not coming.

A marker is a residue; a clade is a placement on a tree. The residue can
be read from one read, because a short conserved peptide sits directly
beside it and says where it is. A clade has no such peptide: it is
decided by the pattern of a whole haemagglutinin against the
haemagglutinins of every other virus, so it needs a near-complete
segment, which exists only once the reads have been assembled. The
anchor flucut uses needs a fixed position in conserved context, which is
the opposite of a site that is informative because it varies.

There is a practical reason as well. Clade nomenclatures are revised,
and a table built into a program cannot follow them: it would name a
clade correctly this year and wrongly the next without anything in the
program having changed. The tools that do assign clades are maintained
with their nomenclature, which is what makes them right.

So assemble first and then run one of them on the consensus:

* **Nextclade** with an avian A(H5) dataset, which assigns the clade and
  also reads the cleavage site from the assembled haemagglutinin. Pin
  the dataset tag you used and record it beside the result: the same
  sequence can be placed differently under a later dataset.
* **LABEL**, which IRMA ships, if you already run IRMA. Its H5 module
  classifies the haemagglutinin with hidden Markov models, independently
  of Nextclade. Where the two disagree, the sequence is worth looking at.

The two readings answer different questions and both are worth having.
flucut tells you, while the run is still going and read by read, which
residues the sample carries and in what proportion — including a residue
present in only a part of the population, which a consensus rounds away.
A clade classifier tells you, once a consensus exists, which lineage the
virus belongs to. Neither replaces the other.

Adding a marker
---------------

The table is not in the program sources: it is the metadata file
``metadata/markers.yaml`` of the repository, which the build turns into a
header. A marker is added by writing a record there — its anchor
peptide, where the window lies beside it, the positions with the
convention they are counted in, and one line saying what the residue
means — and rebuilding. The column of ``summary.tsv``, the object of the
JSON summary and the row of the report follow from the record, and no C
source changes.

The anchors, the thresholds and the files of the code are described in
the design notes at the end of this page.

Design notes
------------

This part is for readers who want to know how the anchors are built, why
the thresholds are what they are, and where the code is.

The anchor pattern
..................

The peptide of an anchor is a pattern: a residue, a ``.`` which any
residue matches, or a class such as ``[AS]``. The classes keep an anchor
which has to cover several subtypes specific enough not to be found
elsewhere in the segment. The anchor of the receptor-binding site, for
instance, is

.. code-block:: text

   R[IM][DENST][YFIHV][YFSH]W[TSALGMI][LIVM]

which is the conserved arginine of the 220-loop, four residues which
vary with the subtype, and the tryptophan after them: the three residues
before it are 226, 227 and 228 in H3 numbering. Written loosely enough
to cover the subtypes without the classes, the same pattern also matches
sequence which is not the site.
The anchors of ``PB2-701`` and ``M2-31`` carry a class for the one
residue that differs between viruses of the same subtype: lysine or
arginine at PB2 702 (``[KR]RYGPALS``; most recent human H3N2 viruses have
arginine) and isoleucine or threonine at the last residue of ``IIGILHL[IT]``.
A reference whose own residue is not in the class gives no marker.

The anchor is searched with the aligner used for the primers (edlib,
infix, the IUPAC codes equal to their bases) and with the same errors
allowed as for a probe. A window before the anchor is counted from the
first base of the match, one after it from the last, so an indel inside
the anchor moves neither. An anchor which another stretch of the segment
could answer for would report the residue of the wrong place, which is
why both checks of the anchor are made for every reference when a run
starts.

Every anchor is checked against the whole built-in reference set, not
only against the test data. A reference lacks a marker where its anchor
cannot be built: the HA references of H13 and H16 have no
receptor-binding anchor, because their 220-loop lacks the conserved
tryptophan; some N7 neuraminidases have no oseltamivir anchor, because
the bases of the anchor are also found, within the errors allowed, on
the other strand elsewhere in the segment. In neither case does an
anchor land somewhere else: a sample of that reference reads the
marker with the anchor of another reference of the segment, as above,
or not at all. In the influenza B references no anchor of the table is
found at all.

A read which shares none of the residues of the anchor gives no value.
The margin is wide enough for a strain difference: between any two
built-in references of the same marker, the fewest shared residues of
the eight is two (the receptor-binding anchor, between the most distant
subtypes).

Which reads are read
....................

A read of a whole amplicon (Nanopore) is located on a reference, so only
the markers of that reference's segment are looked for in it, and each
anchor first near where the read's place on the reference puts it (the
whole read is searched only if it is not found there). A segment can
keep several references close to the sample (see *The built-in
references* in :doc:`internal_priming`), and its reads are placed on any of
them: a read is searched with the anchors of the reference it lies on,
and its value is counted with the reference chosen for the segment, so
that the reads of all the kept references add up to one count. If the
read's reference lacks an anchor of the marker, the whole read is
searched with the anchors of the chosen reference. A Nanopore read placed
on no segment gives no marker, as it gives no cleavage site: what it is
a read of is not known. A read of a fragment (Illumina) which covers a
marker usually carries no primer and is not located at all: every marker
is looked for, and the anchors themselves say which ones the read
covers.

A read with an internal deletion gives a marker only where the anchor
and the window lie on the same side of its junction. Such a read is two
flanks of the segment joined, and the bases before the junction come
from somewhere else entirely. A read whose junction was not located
gives no marker at all. The same holds for the short deletions beside
the junction, which are missing stretches of the segment just as the
junction is, and for a primer which matched inside a read. The anchor
must also lie in the stretch of the reference the read covers, so that
an anchor found where the read does not reach gives nothing.

What a marker says does not depend on how the reads are written: the
cuts and the kept part are those of the read as it arrived, whether or
not ``--deletions`` writes it in pieces, and a read a category filter
leaves out of the output is still read for its markers. Which bases of a
read are the template is a property of the data; which reads are written
is a choice.

Why these thresholds
....................

The floors of the verdict table (20 reads, 60% to be ``firm``, 35% below
which nothing is reported) and the tenth of the reads for a value the
sample holds are defaults, set from Nanopore reads of one laboratory and
compared with the IRMA consensus of the same reads. The reasoning:

* The anchor is conserved, so the share of reads agreeing on its
  residues says how much the reads of a sample agree where nothing is
  difficult. The chemistries separate by themselves on it, as they do on
  the control windows of the cleavage site, so the floor below which a
  minority is not told from the errors of the reads is read from the
  reads in hand and not from a rule naming the chemistry.
* A value carried by less than a tenth of the reads is not counted as one
  the sample holds because, on the reads of the older chemistry, the
  disagreement at the anchor alone is of that size.
* A marker is worth reading from the reads rather than the consensus
  because a consensus rounds a minority away: residues carried by a
  tenth of the reads or more are sometimes not the one in the consensus
  of the same reads, and a sample holding two segments of a gene, one of
  which resists a drug, shows only the other in its consensus.

The values read as single residues agree with the consensus of the same
reads read at the same anchored position, wherever the reads gave a
value and the anchor peptide is in the consensus; where they differ, the
sample is one whose reads carry both residues and the consensus has to
pick one.

The measurements are in ``results/studies/residue_calls_by_trimming/`` and the
study is described in
``manuscript-preparatory-work/study-result-summaries/genome_wide_consensus_changes.md`` of the
project.

The markers read over a long window
...................................

``PB1-F2`` needs the position of the first stop codon in a window of 92
codons, and ``NA-stalk`` the distance between two anchors several
hundred bases apart. One indel anywhere in such a window changes what is
read, so on Nanopore reads they are often ``unresolved`` or read from
too few reads, and the distribution of their values is spread over
neighbouring lengths. ``NA-stalk`` suffers most because it needs both of
its anchors in one read. ``NS1-tail`` is read over 16 codons but does not
suffer from this, because its value is read backwards from the stop
codon.

How many reads reach a marker
.............................

The markers near a segment terminus are reached by more of the reads
searched than those in the middle of their segment (``PB2-627``,
``HA-226-228``, ``NA-275``). Samples with many defective genomes keep
the two ends of a segment and lose the middle, and the markers in the
middle are also the ones whose reads a putative internal priming site takes
away; the read counts reported say so. Refusing a read which shares no
residue with the anchor costs few reads, except in a strain whose own
anchor differs from that of every built-in reference: most of its reads
are then refused at that marker, and the verdict rests on the rest.
Reading a marker only from the bases flucut keeps costs reads only where
the artefact was, for example where the anchor of ``PB2-627`` sits on an
putative internal priming site of the Uni12 primer, which flucut reports in its
own table of internal priming.

What the markers do not do
..........................

A marker is a residue beside a conserved anchor, readable from one read;
a clade is a placement on a tree. The clade work belongs to a classifier
run on the consensus afterwards, as described above, with the dataset
tag recorded beside the result.

In the code
...........

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - file
     - what it holds
   * - ``src/seq/search/anchor-site.h``, ``.c``
     - an anchor: building it from a reference, finding it in a read,
       reading the bases beside it. Not specific to the markers
   * - ``metadata/markers.yaml``
     - **the table itself**: one record per marker, with its anchor, its
       positions, their numbering convention and its meaning. A marker
       is added or changed here, not in the sources
   * - ``scripts/markers-table.awk``
     - turns that file into ``obj/markers-table.h`` when the program is
       built (awk only, so that building flucut still needs nothing but
       a C compiler and ``make``)
   * - ``src/seq/markers/markers.h``, ``.c``
     - the patterns, and the anchors of each marker in each reference
   * - ``src/seq/markers/marker-read.h``, ``.c``
     - reading the markers out of one read
   * - ``src/analysis/marker-counts.h``, ``.c``
     - the values counted over the reads of a sample, and what they say
   * - ``src/core/trimmer.c``
     - which reads are read, per platform, and the junction of a read
       with an internal deletion
   * - ``src/analysis/counter.c``, ``src/analysis/counter-save.c``
     - the values of a group of input files, merged over the threads and
       saved for ``--resume``
   * - ``src/reports/json/json-markers.c``,
       ``src/reports/html/html-report-markers.c``, ``src/io/results.c``
     - the outputs
