Command line reference
======================

::

   flucut [options] <input>...

Arguments
---------

``<input>``
   A FASTQ file (optionally gzipped), an unaligned BAM file, or a
   directory of such files (recognised by the suffixes ``.fastq``,
   ``.fq``, optionally followed by ``.gz``, and ``.bam``; e.g. a barcode
   directory of a MinKNOW run, whose files are trimmed into one output).
   A directory with subdirectories whose name starts with ``barcode``
   (e.g. the ``fastq_pass`` directory of a MinKNOW run) gives one output
   for each of them, and the files beside them are not read. Each group
   of files gives one output (:doc:`output`).

Options
-------

``-o, --outdir <dir>``
   The output directory, created if needed. Default: ``flucut-output``.

``--virus <a|b|both>``
   The types of influenza the run may hold (:doc:`primers`): ``a``,
   ``b`` or ``both`` (default). It chooses the primers searched and the
   built-in references used; the type of each sample is then read from
   the references its reads were located in, and its reads are trimmed
   with the primers of that type alone. Give a single type for a run
   which holds one, to search fewer primers and download one reference
   set::

      flucut --virus b -o trimmed fastq_pass

   It also sets the numbering of a segment given by its number to that
   of the type (influenza B numbers PB1 1 and PB2 2); a gene name means
   the same in both.

``-s, --scheme <name>``
   The primer scheme (:doc:`primers`): ``uni12-mbt13+ibv-ga2``,
   ``uni12-mbt13``, ``ibv-ga2``, ``mbt``, ``uni``, ``opti`` or
   ``uni-inf``, or several joined by ``+`` (e.g. ``opti+ibv-ga2``), or
   ``auto``: the scheme of influenza A chosen by the primer tails found
   in the first reads of the first input file (with ``ibv-ga2`` added
   when ``--virus`` includes influenza B). The choice and the counts it
   was made on are in the messages and in the reports. Default: ``auto``; a scheme given, e.g. ``uni12-mbt13+ibv-ga2``,
   is used as it is.

``-r, --references <file>``
   The references against which each read end is classified as terminal or
   internally primed (:doc:`internal_priming`); the trimming mode follows
   from this. The conserved termini are kept at the ends confidently
   classified as terminal (complete segment ends) and the whole primer is
   removed elsewhere (an internal or an unclassified end is cut when
   unsure). There is no separate option to choose the mode
   (:doc:`how_it_works`). Three forms:

   * **default** (no ``-r``): the set named by the key ``references`` of
     the configuration file, if there is one (:doc:`irma`), else the
     built-in reference set (complete segments of several influenza A
     subtypes and of influenza B, following ``--virus``), downloaded on
     first use (:doc:`internal_priming`);
   * ``-r <file>``: that FASTA file of segment references;
   * ``-r off``: no references, every primer-derived base removed.

   The messages and reports name a reference with its segment when its
   description (the header after the name) says it: ``segment <n>``
   (as in the NCBI records), or a gene or protein name (e.g. ``HA``,
   ``hemagglutinin``, or the IRMA names like ``A_HA_H5``). Default:
   none.

``--adapters <kits>``
   The sequencing adapters of Oxford Nanopore searched at the read ends
   at which no primer is found (:doc:`how_it_works`): a comma-separated
   list of ``nb`` (native barcoding), ``rbk`` (rapid barcoding) and
   ``lsk`` (ligation, without barcodes), or ``none``. Default:
   ``nb,rbk,lsk``.

``-e, --max-errors <x>``
   The errors allowed in a primer: a percentage of the length of the
   primer (``20%``; also as a fraction below 1, ``0.2``), a whole number
   of bases (``3``), or ``auto``:
   decided from the error rate of the primer alignments in the first
   1000 reads of the first input file (searched with 20%): 20% (2 errors
   in Uni12), or 30% (3 errors) if that rate is at least 4%
   (:doc:`how_it_works`). The value
   decided and the rate measured are in the messages (``-v``) and in the
   reports. On Illumina reads (``-p illumina``, or Illumina read from
   the reads by ``-p auto``), ``auto`` is 15%, not measured.
   Default: ``auto``.

``-p, --platform <p>``
   ``nanopore``: reads of whole amplicons, with flanking bases
   and adapters before the primers. ``illumina``: reads of fragments of
   the amplicons (e.g. after tagmentation), whose adapters were removed
   by the instrument: a primer, when there is one, is at the start of
   the read; the window is 10 bases and the Nanopore adapters are not
   searched (unless ``-w`` or ``--adapters`` are given); with
   ``--references``, the read ends are located by their k-mers only,
   without the exhaustive search of those the k-mers do not locate (with
   the few errors of Illumina reads, a read end of a segment shares
   exact k-mers with its reference; the reads of the host, which belong
   to no reference, would each be aligned to every reference: 3 times
   slower on a run of milk samples). With the
   window of 100 bases, a primer-like site in the first 100 bases of an
   Illumina read would be taken for the primer (:doc:`performance`).
   ``auto``: read from the lengths of the first 1000 reads of the first
   input file. Reads of a fixed length, none longer than 320 bases, are
   Illumina reads; anything else is taken as nanopore, so the settings
   change only on clear evidence (:ref:`platform-check`). Default:
   ``auto``.

   A platform given is checked against the same reads. If they are
   clearly of the other platform, flucut stops before trimming and says
   what to pass instead, because the output would otherwise look
   ordinary and be wrong: the nanopore settings cut Illumina fragments
   where a primer matches by chance inside them and drop the short
   ones; the Illumina settings miss the primers behind the flanks and
   adapters of whole amplicons. If they only may be of the other
   platform, flucut runs as asked and warns, and the reports say so::

      flucut -p nanopore reads_R1.fastq.gz   # Illumina reads: stops
      flucut reads_R1.fastq.gz reads_R2.fastq.gz   # read as Illumina

``--no-platform-check``
   Run with the platform of ``-p`` even if the first reads are clearly
   of the other one (needs ``-p nanopore`` or ``-p illumina``). The
   warning and the remark in the reports are still written. Use it only
   to compare the settings of the two platforms on the same reads.

``-w, --window <n>``
   A primer is accepted at an end only if it begins (left end) or ends
   (right end) within ``<n>`` bases of that end of the read. Default:
   100; on Illumina reads (``-p illumina``, or read from the reads),
   10.

``-m, --min-length <n>``
   Reads shorter than ``<n>`` bases after the trimming are not written.
   Default: 50 (a few bases left between two primers, or after an
   adapter, are not a read of a segment); on Illumina reads, 1, so
   that no read is dropped for its length and the two files of paired
   reads keep the same reads. Empty reads, e.g. primer dimers, are never
   written.

``-j, --threads <n>``
   The number of worker threads (1 to 256; default 4), each trimming
   batches of 1000 reads (:doc:`how_it_works`). The output does not
   depend on it.
   Default: 4.

``--compress-level <n>``
   The gzip compression level of the outputs, 1 to 12 (the levels of
   libdeflate, with which they are compressed). A higher level gives
   smaller files, and takes longer (:doc:`performance`). Default: 6.

``--no-tags``
   Do not append the tags to the read titles.

``--chimeras <how>``
   What is written of a read which contains several amplicons, joined
   end to end (:doc:`internal_priming`): ``cut`` (the default) writes
   each amplicon as a record of its own; ``keep`` writes the read whole,
   with the primers at the junctions inside it left in place; ``filter``
   writes nothing (the amplicons are still analyzed and counted).
   Example::

      flucut --chimeras keep -o trimmed barcode01/

``--by-category``
   Write the reads of each input to seven files, one for each category of
   reads, instead of ``<name>.fastq.gz``: 5' terminal reads, internally
   primed at the 5' end, internally primed at the 3' end only, internal
   deletions, fragments (no 5' primer), complete amplicons the
   references place on no segment, and the other reads placed on no
   segment (:ref:`reads-by-category`). It needs the references (not
   ``-r off``).
   Example::

      flucut --by-category -o trimmed barcode01/

``--deletions <how>``
   What is written of a read with an internal deletion (e.g. of a
   defective interfering genome; :ref:`cut-deletions`): ``cut`` (the
   default) writes its two flanks, cut at the junction, as two records,
   so that a program which maps the reads to the whole segment gets two
   reads which each lie in one place, instead of one read with a gap
   (each flank is cut again at the short deletions next to the
   junction);
   ``keep`` writes the read whole; ``filter`` writes nothing (for an
   assembly without the deletion genomes; the reads are still analyzed
   and counted). ``cut`` and ``filter`` need the references: with
   ``-r off`` the reads are written whole. Example::

      flucut --deletions filter -o trimmed barcode01/

``--internal-primers <how>``
   What is done with the primer at an end which is not confidently the
   end of a segment (internal priming, an end whose place is not
   located, a primer which does not bind the segment, or a primer of
   the other end of the scheme found at the end of the read where no
   primer of that end was found): ``remove``
   (the default) removes the whole primer with its tail and what lies
   outside it, so that no base of the primer reaches the consensus;
   ``keep`` leaves the conserved terminus of the primer in the read.
   At an end confidently terminal the conserved terminus is always kept.
   ``keep`` needs the references (not ``-r off``). Example::

      flucut --internal-primers keep -o trimmed barcode01/

``--tails <how>``
   What is done with the tail of a primer and what lies outside it
   (adapters, barcodes) at an end where the primer is kept:
   ``remove`` (the default) or ``keep``. Where the primer is removed,
   the tail and what lies outside it go with it. With ``--internal-primers
   keep --tails keep`` the reads are written as they were read, except
   for what other options change (``--deletions``, ``--chimeras``).
   ``keep`` needs the references (not ``-r off``). Example::

      flucut --internal-primers keep --tails keep --deletions keep \
          -o untrimmed barcode01/

``--unplaced <how>``
   What is written of the reads which the references place on no
   segment (:ref:`reads-by-category`): ``keep`` (the default) writes
   them all, ``filter`` none; ``filter-fragment`` writes only the
   unplaced amplicons (a primer at both ends, the length of a segment:
   most likely influenza the references do not fit), leaving out the
   unplaced fragments, mostly not influenza; ``filter-amplicon`` the
   reverse. The reads left out are still analyzed and counted. The
   filters need the references. Example::

      flucut --unplaced filter-fragment -o trimmed barcode01/

Classification against the references
-------------------------------------

These options are used with ``--references``.

``--probe-len <n>``
   The number of bases after the primer of an end located in the
   references. At least 16. Default: 32.

``--probe-errors <x>``
   The errors allowed in a probe, as a percentage of its length
   (``20%``, from 0% to below 100%) or as a fraction (``0.2``).
   Default: 20%.

``--terminal-window <n>``
   A probe which begins within ``<n>`` bases of the terminus of a segment
   is terminal. The bases are counted from the first (or last) base of
   the template of the reference record, after its conserved terminus,
   or from the first (or last) base of a record which lacks it
   (:doc:`internal_priming`). Default: 10.

``--exhaustive-search``
   Align each probe to the whole of every reference, without the k-mer
   index (slower; for checking the index).

``--segment <s>``
   Classify the read ends against the references of one segment only,
   given by its number (``1`` to ``8``, in the numbering of ``--virus``)
   or its gene (e.g. ``HA``, in any case, which means the same in both
   types). For runs which contain one segment alone, e.g. an HA
   amplicon::

      flucut --segment HA -o trimmed fastq_pass

   The probes are not compared to the other segments: this is faster,
   and no read end is placed in another segment by a chance match. The
   report then shows that segment only (as with ``--report-segment``).

   Do not use it on reads of the whole genome: the read ends of the
   other segments are then not located, so that every primer base is
   removed from them (their conserved termini are not kept) and they
   are counted as not located in all outputs. The segment of a
   reference is taken from its FASTA description (:doc:`reports`).
   Default: all segments.

``--report-segment <s>``
   Show in the HTML report only the references of one segment, given by
   its number (``1`` to ``8``) or its gene (e.g. ``HA``, in any case):
   the putative internal priming sites, the complete amplicons and the coverage
   are those of that segment only. For example, to look at the HA
   alone::

      flucut --report-segment HA -o trimmed fastq_pass

   Only the report changes: the reads are classified against all the
   references and trimmed as without the option, and the tables and the
   JSON summary still describe all the references. The segment of a
   reference is taken from its FASTA description (:doc:`reports`); a
   reference whose description names no segment is not shown. Default:
   all segments.

Live mode
---------

The live mode (:doc:`live`): its options can only be given with
``--live``.

``--live``
   Trim the files of the input directories as they are written (e.g. by
   MinKNOW), appending to the outputs and updating the tables and
   reports after each file; stop at the end of the run (a file
   ``final_summary_*.txt`` in an input directory or in its parent),
   after ``--timeout``, or with Ctrl-C. The inputs must be directories.

``--timeout <t>``
   Also stop after ``<t>`` without new files (e.g. ``30s``, ``60m``,
   ``2h``; a number: minutes). Default: none.

``--min-age <t>``
   Trim a file only ``<t>`` after its last change (e.g. ``30s``,
   ``2m``; a number: seconds). Default: 60 seconds.

``--scan-interval <s>``
   Seconds between the scans of the input directories (at most 3600).
   Default: 10.

Other options
-------------

``--resume``
   Continue an interrupted run with the same output directory. In a
   normal run, the samples already trimmed completely are skipped
   (their outputs and counts are kept) and the others are trimmed from
   the beginning; when all are complete, only the tables and reports are
   written again. The state of each sample is kept in
   ``outdir/.flucut-state/``; in the live mode, the files already trimmed are
   skipped and the outputs and counts of each sample are continued
   (:doc:`live`). Run it with the same inputs and options as the
   interrupted run.

``-q, --quiet``
   Only error messages.
``-v, --verbose``
   Additional information: the values of the options, the path of the
   dashboard at the start, and for each sample the references chosen for
   its HA and NA, and at its end its subtype, the cleavage site of its HA
   and the markers which deserve attention. The rest is in the dashboard.
``-D, --debug``
   Debugging information.
``-L, --logfile <file>``
   The messages to a file instead of the standard error.
``-h, --help``
   The help, with the list of the schemes.
``-V, --version``
   The version.

Only one of ``-q``, ``-v`` and ``-D`` can be given. Invalid values of the
options are errors (exit status 1), reported with the usage.

The messages go to the standard error; in a terminal they are colored by
their kind:

- ``SUCCESS`` (green): the start of the trimming of each sample (e.g.
  ``Trimming run1/barcode01.fastq.gz (1 of 3)...``, or ``Trimming
  barcode01, 12 files (1 of 3)...`` for a directory), and, at the end,
  the reads written for each output and the reports;
- ``WARNING`` (magenta): something to look at, e.g. the reads of a
  segment which fit no reference of the set, or files of reads ignored
  beside the barcode directories;
- ``ERROR`` (red): the program stops;
- with ``-v``, also ``PARAM`` (blue: the values of the options),
  ``PHASE`` (bright yellow: the steps, e.g. writing the reports)
  and ``INFO`` (yellow: the scheme and its primers, the input groups,
  the references read, the internally primed ends, the complete
  amplicons shorter than the closest reference (below 90% of its
  length: internal priming or deletions; with ``-r``), named by their
  segment when the reference says it, as in ``HA segment: 4 of 9
  complete amplicons shorter than the closest reference (NC_004908.1,
  1714 bases)``, the lengths of the amplicons without references, the
  tables written).

Without ``-v``, a run thus prints a green line when the trimming of each
sample starts and, at the end, one for each output, the warnings if any,
and a green line for the reports. What was found in each sample (internal
priming, deletions, subtype, cleavage site, markers) is in the dashboard,
and the main findings are also printed with ``-v``.
