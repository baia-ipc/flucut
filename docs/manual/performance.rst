Performance and accuracy
========================

The numbers of this chapter come from the benchmark of the repository
(``benchmark/``): the README of each of its directories says what is
run, on which data and how. The comparison with the other trimmers is
run by ``benchmark/trimmers/run.sh``, with the configurations of
``benchmark/trimmers/trimmers.py`` and the scoring scripts of
``read-simulation`` (``eval-tools/``), on reads simulated by
``read-simulation simulate``, so that the origin of every base
is known (``benchmark/trimmers/README.md``); it writes its results as
tables, those of the manuscript among them. One real run, from
Illumina, has been measured (below).

A real run: the artefact in a public consensus
-----------------------------------------------

Of the H5N1 HA records of GenBank, 109 have AAA at the codon
of the Uni12-like site (29777 have ATA);
8 of them link to raw reads in SRA, all from the USDA surveillance of
H5N1 in dairy cattle (Illumina NextSeq 2000, paired reads of 148
bases). One of them, SRR34913296 (A/cattle/CA/25-020784-009-original/
2025, HA consensus PX279898.1), was analysed with
``benchmark/public_runs/run-real-illumina.sh``:

- the reads which cover the codon and start at least 10 bases before
  the site, from amplicons started before it, have ATA in 35, AAA in 2;
  those which start at the site have AAA in 92 of 94: the AAA of the
  consensus is the primer's, not the virus';
- IRMA (FLU) on the untrimmed reads gives AAA, as in GenBank; on the
  reads trimmed by flucut (``-p illumina``), ATA; this is the only
  difference in the 8 segments;
- flucut kept 99.1% of the bases (HA coverage 1013 instead of 1018).

With the Nanopore settings (a window of 100 bases), flucut takes the
Uni12-like site for the primer in the reads which pass it within their
first 100 bases, and cuts them there: the reads which show ATA were
lost (10 left over the codon). ``-p illumina`` (a window of 10 bases:
the primer, when there is one, is at the start of an Illumina read)
is needed for such reads.

The consensus
-------------

Two genomes were simulated: a circulating H5N1 virus close to the
built-in references (90-98.5% identical) and a genome far from them
(A/Puerto Rico/8/1934 with the HA of A/chicken/Cambodia/X0815302/2013,
84-92%). Both HA carry the Uni12-like putative internal priming site. 3200 reads
per set (400 per segment, 60% of the HA reads started at the internal
site, random flanks of 0-40 bases at each end, about 4% errors), five
seeds, assembled by IRMA 1.4.0 (FLU-minion) with the reference
elongation:

- with its default options flucut is the only tool compared whose
  consensus reaches both ends of all eight segments without error: it
  keeps the conserved terminus at the ends it classifies as terminal
  (:doc:`irma`); the tools which remove the primers leave the consensus
  about 200 bases short at the segment ends (25 per segment lie under
  the primers), and so does flucut with ``-r off``;
- every tool which removes the primers gives the template codon ATA at
  the putative internal site; on the far genome the untrimmed reads give the
  primer's AAA in 4 of 5 seeds.

The reads
---------

Bases of the reads of the near genome by their true origin, after the
trimming (median of five seeds; template removed includes the template
of the reads not written):

=========================== ========= ======== ======== ===========
tool                        template  primer   flank    internal
                            removed   tails    kept     site kept
                                      kept
=========================== ========= ======== ======== ===========
untrimmed                   0         29047    128053   2687
flucut                      865       111      7980     47
flucut ``-r off --virus a`` 917       103      7739     47
BBDuk, tuned                2511      106      9887     286
dorado trim                 2686      478      12505    87
cutadapt, tuned             95386     758      16530    319
=========================== ========= ======== ======== ===========

flucut with its defaults also keeps about 72,000 bases of conserved
termini, on purpose. cutadapt (``-g`` and ``-a``, not anchored, as the
reads have flanking bases) removes everything before a primer-like
sequence found anywhere in a read: the PA of this virus carries one with
a single mismatch from Uni12, and every full-length PA read is cut
there. On reads which begin with the primer, anchored cutadapt removes
fewer template bases than flucut (168 against 1056) and leaves more
primer bases at the putative internal site (108 against 17).

Reads with barcodes
-------------------

On reads simulated with the native barcoding adapters of Oxford
Nanopore (NB01-NB04) outside the primers, flucut removes the adapters
too, at the read ends where it finds no primer (``--adapters``, on by
default): 879 to 1061 adapter bases are left of about 423,000, 70 to
107 template bases removed. Barbell leaves 5739 to 5904 and removes
1917 to 2200; dorado (``dorado demux``, then ``dorado trim``) leaves
364 to 400 and removes 3469 to 3874.

Speed and memory
----------------

On 32000 reads of the near genome (the reads of one seed ten times;
``benchmark/scoring/measure.py``), with 4 threads where the tool
has an option for it, confined to the four quietest processors of a
64-core machine (two Intel Xeon Gold 6154), median of five rounds:
flucut 4.86 s and 110 MB with its default options, 2.22 s and 73 MB
without references (``-r off --virus a``), 2.89 s with the 8 segments
of the genome as references; cutadapt 2.55 s (43 MB), BBDuk 2.77 s
(457 MB), the IRMA-core trimmer (one thread) 6.13 s (12 MB), dorado
trim 6.44 s (519 MB), Porechop_ABI 9.27 s (246 MB), minimap2 with
samtools ampliconclip 12.4 s (124 MB). Most of the time of flucut with
its defaults is the classification against the 168 built-in
references.

The output is compressed with libdeflate; the level is set by
``--compress-level`` (the same reads, flucut with its defaults, median
of three rounds; ``benchmark/scoring/measure.py``):

.. list-table::
   :header-rows: 1

   * - level
     - 1 thread, wall s
     - 4 threads, wall s
     - 4 threads, CPU s
     - output MB
   * - 1
     - 8.18
     - 4.63
     - 8.38
     - 48
   * - 4
     - 8.53
     - 4.75
     - 8.76
     - 42
   * - 6 (default)
     - 8.81
     - 4.82
     - 9.03
     - 39
   * - 9
     - 10.20
     - 5.22
     - 10.44
     - 37

