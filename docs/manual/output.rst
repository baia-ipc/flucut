Outputs
=======

The inputs are read as groups of files, each of which gives one
output, ``<outdir>/<name>.fastq.gz``:

* a file of reads given directly is a group, named as the file without
  its suffix (``.fastq``, ``.fq``, optionally ``.gz``, or ``.bam``);
* a directory is a group of its files of reads, named as the directory;
* unless the directory contains subdirectories whose name starts with
  ``barcode`` (the ``fastq_pass`` directory of a MinKNOW run, with its
  ``barcodeNN`` directories): then each of them is a group, named as the
  subdirectory; the files beside them are not read (a warning is given),
  and the other subdirectories (e.g. ``unclassified``) are ignored.

The files of a directory are read in the order of their names. Two
groups with the same name are an error, as one would overwrite the
other. ``summary.tsv`` and ``lengths.tsv`` have one part for each group.

The output directory also contains the reports of the run
(:doc:`reports`): ``flucut_report.html``, the HTML report,
``flucut_dashboard.html``, the dashboard with which the run can be
followed, and ``flucut_summary.json``, the same content for programs,
with the statistics of all reads and of each group.

The trimmed reads
-----------------

``<name>.fastq.gz`` (gzip, FASTQ) contains the reads which are not empty
and not shorter than ``-m`` bases after the trimming, in the order of the
input, in their original orientation, with their quality values cut as
the sequence. Their title is the original title followed by tags in the
SAM text format, separated by tabs (as in the FASTQ written by Dorado),
unless ``--no-tags`` is given:

======== ============================================================
tag      meaning
======== ============================================================
``fs``   strand of the amplicon: ``+``, ``-``, or ``.`` (no primer)
``fl``   the primer found at the left end (Uni12 side)
``fr``   the primer found at the right end (Uni13 side)
``tl``   bases removed at the start of the read
``tr``   bases removed at the end of the read
``ni``   primer matches inside the read (if any)
``a5``   the kit of the adapter removed at the start of the read
         (``nb``, ``rbk`` or ``lsk``; only at an end without a
         primer, see :doc:`how_it_works`)
``a3``   the same, at the end of the read
``ff``   a primer of the left end (Uni12 side) found at the right
         end, reverse-complemented, where no primer of the right end
         was found: it primed the 3' end of the amplicon
         (:doc:`internal_priming`); it is removed whole
``ol``   with ``-r``: origin of the left end (``terminal``,
         ``internal`` or ``unknown``)
``or``   the same for the right end
``of``   the same for the primer of ``ff``
``ml``   with ``-r``: where the probe of the left end mapped,
         ``<reference>:<position>:<strand>`` (1-based position on the
         plus strand)
``mr``   the same for the right end
``mf``   the same for the primer of ``ff``
``ct``   with ``-r``: the category of the read: ``terminal_5p``,
         ``internal_5p``, ``internal_3p``, ``deletion``, ``fragment``,
         ``unplaced_amplicon`` or ``unplaced_fragment`` (see
         :ref:`reads-by-category`)
``sp``   ``<k>/<n>``: the record is part ``k`` of the ``n`` parts of a
         read which contained several amplicons (see below)
``jf``   ``<k>/<n>``: the record is piece ``k`` of the ``n`` pieces of
         a read cut at the junction of its internal deletion, and at
         the short deletions next to it (``--deletions cut``, the
         default, see :ref:`cut-deletions`)
======== ============================================================

The left and right ends are those of the amplicon: for a read of the
minus strand, the left end is at the end of the read. IRMA accepts the
tags (:doc:`irma`).

A read which contains several amplicons, joined end to end, is split at
their junctions (:doc:`internal_priming`), and each part is written as a
record of its own. The name of the read (the first word of the title) is
followed by ``_1``, ``_2``, ... so that the names stay unique, and the
tags, ``tl`` and ``tr`` included, describe the part. ``--chimeras keep``
writes one record for each read, ``--chimeras filter`` none for such a
read.

.. _reads-by-category:

Reads by category
-----------------

With references, each read written belongs to one of seven categories,
given by its ``ct`` tag. The first five are the groups of the coverage
plot of the HTML report (:doc:`reports`), which describes how the reads
are told apart:

===================== ===================================== ===============
``ct``                reads                                 in the plot
===================== ===================================== ===============
``terminal_5p``       5' terminal reads: the amplicon       5' terminal
                      started at a segment end (its 5' end  (blue)
                      carries a primer there), and its 3'
                      end was not internally primed; the
                      read may end before its 3' end
``internal_5p``       internally primed at the 5' end: the  internally
                      amplicon started inside the segment   primed
                                                            (magenta)
``internal_3p``       internally primed at the 3' end, the  at the 3' end
                      5' end not: a primer annealed inside  (light
                      the segment at the far end of the     magenta)
                      amplicon
``deletion``          internal deletions: the two ends of   internal
                      a segment joined, e.g. defective      deletion
                      interfering genomes                   (violet)
``fragment``          placed on a segment, but without a    fragment
                      primer at the 5' end: broken          (grey)
                      molecules and truncated reads
``unplaced_amplicon`` complete amplicons (a primer at both  not shown
                      ends) of the length of a segment,
                      which the references place on no
                      segment
``unplaced_fragment`` the other reads which the references  not shown
                      place on no segment
===================== ===================================== ===============

A read has one category, the first of this list that applies:

1. ``unplaced_amplicon`` or ``unplaced_fragment``: nothing in the
   references places the read;
2. ``deletion``: its two ends lie on one segment much farther apart than
   the read is long, whatever their origin;
3. ``internal_5p``: its 5' end was internally primed, whatever its 3'
   end, so a read internally primed at both ends is ``internal_5p``;
4. ``internal_3p``: its 3' end was internally primed, its 5' end not;
5. ``terminal_5p``: its 5' end is at a segment terminus; otherwise
   ``fragment``.

The single category does not hide the other end: the tags ``ol``,
``or`` and ``of`` give the origin of each end of every read, and the
summary counts the ends by origin and the putative internal priming sites of each
end, with the primer which primed each (:doc:`reports`, ``docs/json_summary.md``).

The 5' end is the end with the Uni12-side primer (left), the 3' end the
end with the Uni13-side primer (right), in the orientation of the
segment; in a read of the minus strand (``fs:Z:-``) the 3' end is at the
start of the read. An end is internally primed when a primer was found
there, the bases after it (the probe) mapped to a reference, and not at
a terminus, within the terminal window and with the rule for ambiguous
locations of :doc:`internal_priming`. At the 3' end the primer is the
Uni13-side primer, or a Uni12-side primer which annealed to the other
strand (the ``ff`` tag). Where a read ends is not evidence: a read which
ends inside a segment without a primer there is a broken molecule, and
is ``terminal_5p`` or ``fragment`` by its 5' end.

``fragment`` means *not shown to be a complete template*, not *short*: a
read placed on a segment without a primer at its 5' end is a fragment
however long it is. ``terminal_5p`` needs only the 5' primer at a terminus, not
the 3' one: a read broken before its 3' end is still a 5' terminal read.

The first five categories need a segment: the probe after a primer, or
a probe found inside the read, must map to a reference. A read with a
primer at both ends whose probes did not map is ``unplaced_amplicon``
when its length is that of a segment: a length is not an identification,
so such a read is counted apart and draws no depth on any segment.
Every other read placed on no segment is ``unplaced_fragment``. These
are both the reads that are not influenza and the reads of an influenza
too far from the references, or of a lineage they lack; flucut does not
tell the two apart. In a sample of influenza these reads are few; in a
sample whose reads are mostly something else they are the bulk, and
keeping them out of ``terminal_5p`` is what keeps the 5' terminal class, the
coverage plot and ``<name>.terminal_5p.fastq.gz`` free of reads that are not
influenza.

``--by-category`` writes the reads of each input to seven files, one for
each category, instead of ``<name>.fastq.gz``::

   flucut --by-category -o trimmed barcode01/

   trimmed/barcode01.terminal_5p.fastq.gz
   trimmed/barcode01.internal_5p.fastq.gz
   trimmed/barcode01.internal_3p.fastq.gz
   trimmed/barcode01.deletion.fastq.gz
   trimmed/barcode01.fragment.fastq.gz
   trimmed/barcode01.unplaced_amplicon.fastq.gz
   trimmed/barcode01.unplaced_fragment.fastq.gz

All seven files are always written, but those of the categories filtered
out (``--deletions filter``, ``--unplaced filter``); one without reads is
an empty gzip file. In each file the reads are in the order of the
input, and together the seven files contain the same reads as
``<name>.fastq.gz`` would. The parts of a split read are each written to
the file of their own category. The tables and the reports have one part
for each input, not for each file; the reads of each file are counted in
the columns ``out_<category>`` of ``summary.tsv``.

The reads placed on no segment can be left out: ``--unplaced filter``
writes none of them, ``--unplaced filter-fragment`` keeps only the
unplaced amplicons (the reads most likely of influenza), ``--unplaced
filter-amplicon`` only the unplaced fragments::

   flucut --unplaced filter-fragment -o trimmed barcode01/

.. note::

   The categories describe reads of whole amplicons, with a primer at
   each end. On fragmented reads without primers (paired Illumina data
   of the kind flucut is not built for) the primer search matches by
   chance: on the simulated datasets of DIPScan flucut (``-p
   illumina``) reported a primer in 0.9 to 1.6% of the reads and
   internal priming in 0.8 to 1.3%, and a few reads per sample (at most
   105 of about a million) were called ``deletion`` away from any
   junction.

.. _cut-deletions:

Reads with an internal deletion, cut at the junction
----------------------------------------------------

A read with an internal deletion (category ``deletion``) is two flanks
of a segment joined at a junction: what lies between them in the
segment is missing in the read. Such a read is written as two records,
its two flanks, cut at the junction (``--deletions cut``, the default).
``--deletions keep`` writes it whole, ``--deletions filter`` not at
all::

   flucut --deletions keep -o trimmed barcode01/

A read has an internal deletion when two parts of the segment at least
80 bases apart are joined inside it: flucut looks for the junction in
every read at least 70 bases shorter than the distance between its two
ends on the segment, and accepts it when the two flanks follow the
segment on either side. The length difference alone does not decide:
the insertions and deletions of a read with many errors can make it
shorter by up to about 100 bases, but they do not join two distant parts
of the segment. A read shorter than that distance by more than 100 bases
and by more than a tenth of it is a deletion read even when its junction
is not found.

A shorter deletion is not seen, and stays in the category its ends give
the read, usually ``terminal_5p``: below 80 bases, a deletion of the read cannot
be told from one that the sample itself has with respect to its
reference, which all its reads carry (60 bases in the stalk of the
neuraminidase of many avian viruses, 15 in NS1 of H5N1).

The bases before the junction in the read are flank 1, those from the
junction on are flank 2; together they are the bases of the read
written whole, with their qualities. The name of the read
is followed by ``_j1`` and ``_j2``, and the records carry the tags of
the read and the tag ``jf`` (``1/2``, ``2/2``): ``ct`` is ``deletion``
for both, ``tl`` and ``tr`` are the bases removed at the two ends of the
read. With ``--by-category`` both flanks are in the file of the
deletions.

Many reads of deletion-containing genomes also lack a few bases next to
their junction: a second, short deletion, of a few to about 50 bases, a
few dozen to about 200 bases from it, which the genomes carry and the
full-length genomes do not. Left in the flank, it can enter the
consensus where these reads are many, and break the reading frame. The
250 bases of each flank next to the junction are therefore aligned to
the reference, and the flank is cut again at each deletion of 6 bases
or more found there. No base of the read is lost: the read is only cut
into more pieces, numbered in the order of the read (``_j1``, ``_j2``,
``_j3``, ... with ``jf`` ``1/3``, ``2/3``, ``3/3``, ...), so that no
piece lacks a base inside it.

A piece shorter than the minimum length (``-m``) is not written. A read
whose ends tell an internal deletion but whose junction could not be
located is written whole. The reads cut are counted in the column
``cut_at_junction`` of ``summary.tsv``, those cut again in
``cut_again``.

summary.tsv
-----------

One line for each input, tab-separated, with a header:

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - column
     - meaning
   * - ``output``
     - the name of the input
   * - ``reads_in``
     - reads read
   * - ``bases_in``
     - their bases
   * - ``reads_out``
     - reads written
   * - ``bases_out``
     - their bases
   * - ``both_ends``
     - reads with the primers of both ends
   * - ``one_end``
     - reads with the primer of one end
   * - ``no_end``
     - reads without primers
   * - ``minus_strand``
     - reads found on the minus strand of the amplicon
   * - ``dimers``
     - primer dimers (both primers, nothing between)
   * - ``too_short``
     - reads not written: empty or shorter than ``-m`` (dimers included)
   * - ``filtered``
     - reads not written, as filtered out (``--deletions filter``,
       ``--unplaced filter*``, ``--chimeras filter``)
   * - ``with_internal_match``
     - reads with primer matches inside them
   * - ``split``
     - reads split into several amplicons; ``reads_in`` and ``bases_in``
       count the reads of the input, all the other columns count each
       part as a read
   * - ``cut_at_junction``
     - reads with an internal deletion cut at their junction
       (``--deletions cut``); ``reads_out``, ``bases_out``,
       ``too_short`` and ``out_deletion`` count each flank as a read
   * - ``cut_again``
     - of those, the reads cut again at a short deletion next to the
       junction (:ref:`cut-deletions`); each piece is counted as a read
   * - ``left_terminal``, ``left_internal``, ``left_unknown``, ``right_terminal``, ``right_internal``, ``right_unknown``
     - with ``-r``: the left and right ends with a primer of that end, by origin (the right ends primed by a Uni12-side primer, tag ``ff``, are counted in the JSON summary); ``NA`` without references
   * - ``short_complete``
     - with ``-r``: complete amplicons shorter than 90% of their reference; ``NA`` without references
   * - ``out_terminal_5p``, ``out_internal_5p``, ``out_internal_3p``, ``out_deletion``, ``out_fragment``, ``out_unplaced_amplicon``, ``out_unplaced_fragment``
     - with ``-r``: the reads written, by category (:ref:`reads-by-category`); their sum is ``reads_out``; ``NA`` without references
   * - ``cleavage_site``, ``cleavage_reads``, ``cleavage_support``, ``cleavage_control``, ``cleavage_multibasic``, ``cleavage_verdict``
     - the cleavage site of the haemagglutinin as the reads carry it
       (:doc:`cleavage_site`): its residues, the reads it was read from,
       the share of them agreeing, the share agreeing beside the site,
       the share of the reads whose own site is multibasic, and how far
       it can be trusted; ``NA`` where it was not read
   * - ``pb2_627``, ``pb2_701``, ``pa_38``, ``na_275``, ``ha_226_228``, ``m2_31``, ``na_stalk``, ``ns1_tail``, ``pb1_f2``
     - one column per marker (:doc:`markers`), named after it: the value
       the reads carry at it, and ``NA`` where it was not read or the
       reads agree on no value. The share of the reads carrying each
       value is in the JSON summary
   * - ``markers_attention``
     - the markers of this sample whose residue deserves a look,
       comma-separated; ``NA`` where there is none

lengths.tsv
-----------

The lengths of the complete amplicons (both primers found; the template
between the two primers), in bins of 10 bases, tab-separated, with a
header: ``output``, ``group`` (the reference to which the probe of the
left end, or else of the right end, mapped; ``not_located``; or ``all``
without references), ``length`` (the start of the bin) and ``reads``.
Only the bins with reads are written; the last bin collects the lengths
from 4000 bases on.

flucut_report.html, flucut_dashboard.html, flucut_summary.json
---------------------------------------------------------------

The reports of the run, always written (:doc:`reports`): the report at
the end of the run; the dashboard and the JSON summary also while it is
in progress, if it has several groups. They contain the settings of the
run and, for each group (a sample), its state and subtype, the reads by
primers found and by origin, their lengths and qualities before and
after the trimming, the segments with their depth, coverage by read
origin and complete amplicons, and the putative internal priming sites. Each is
written to a temporary file (suffix ``.tmp``) and then renamed.

Messages
--------

The messages go to the standard error (or to the file of ``-L``): the
counts of each input, the internal priming found, and the length check
(:doc:`internal_priming`). In a terminal, the banner of flucut is shown
first (not with ``-q`` or ``-L``).
