How it works
============

.. figure:: figures/read_layout.*
   :width: 100%

   The parts of a read of an amplicon, and what each trimming policy
   keeps (``make_diagrams.py``).

The layout of a read
--------------------

A read of an amplicon contains, from one end to the other: flanking
bases (adapter, barcode, or bases of the library preparation), the
primer of one end, the template (the segment), the primer of the other
end, and flanking bases again. It can be sequenced in either
orientation, and it can begin or end inside a primer.

flucut searches the primers of the left end of the scheme at the start
of the read and those of the right end at its end. If the read was
sequenced in the other orientation, the primers are found in its reverse
complement; the positions are always reported in the original read,
which is not reverse-complemented.

The search of a primer
----------------------

A primer is aligned to the read with edit distance (substitutions,
insertions and deletions), allowing ``-e`` errors (a percentage of the
length of the primer: with 20%, 2 errors in Uni12). Degenerate bases
(e.g. the R of Uni12) match any of the bases they stand for, in the primer and in
the read (e.g. N).

At an end of the read, the primer can be partial:

- it can overhang the read, when the read begins inside the primer: the
  missing part is not counted as errors, and up to half of the primer
  can be missing;
- it can lack up to half of its outer bases after some flanking bases,
  when the amplicon was shortened before the adapter was ligated; this
  shorter form must match with one error less than its length allows,
  as a shorter sequence matches by chance more easily.

The whole primer and its shorter forms are searched in one alignment,
in which the missing outer bases cost as many errors as the shorter
form is allowed fewer: the match with the fewest errors, counting this
cost, is taken, and among equally good matches the outermost. The
overhang is considered only if the primer is not found inside the read.
A primer overhanging the read with fewer than seven of its bases inside
it is kept only at an end classified as terminal against the
references, and so never without references; at an end classified as
internal, ten bases inside are needed. A match
at a primer-like site of the genome which the read runs through is not
a primer either (:doc:`internal_priming`).

Where the match ends inside the read is the boundary between primer and
template. Sometimes the read cannot tell where it lies: where the last
primer base, G, meets a template G and the read has an error in the
primer, a match ending one base further in has as few errors as the one
ending before it. The outer end is then taken, so that the base which
may be template is kept. The price is the opposite case, about as
frequent: one of the last primer bases, with a sequencing error, is kept
where it could also be template. Those bases match the template
wherever the primer anneals, so the base kept is the template's own or
an error, never a primer base that differs from the template.

With ``-e auto`` (the default), the errors allowed are decided from the
first 1000 reads of the first input file: the primers are searched in
them with 20% of the primer length, and the error rate of their
alignments (errors per aligned read base) is measured. Below 4%, 20% is
used; from 4% on, 30% (3 errors in Uni12, 6 in the tailed Uni13). On reads simulated with mean
error rates of 1, 2, 4, 8 and 12% (measured: 0.9, 1.7, 3.0, 5.0 and
6.3%: the alignments with more errors than allowed are not found), 20%
left few primer bases up to 4%; at 8 and 12%, 30% left 4 times fewer
primer bases and 2 to 4 times fewer bases of the putative internal priming site
than 20%, at the cost of about 3 times more template bases removed
(the step ``errors`` of ``benchmark/trimmers/run.sh``). The rule has two values and
one threshold, measured once, before the trimming.

With ``-p illumina``, ``-e auto`` is 15% and nothing is measured. The
rule is one for the error rates of Nanopore reads, and on reads of
fragments the measurement does not measure the reads: few of them start
at an amplicon end, so most primers found in the first reads are chance
matches of part of a primer at a read start, with many errors. On four
public Illumina runs of influenza B (paired reads of fragmented
amplicons, about 0.15% of them starting at a segment terminus) it
measured 7 to 11% and would have allowed 30%, which put a primer at the
left end of 27 to 32% of the reads.

The 15% was measured on the first 200,000 reads of those four runs and
of an Illumina run of influenza A (SRR34913296), with 20, 15, 10 and 5%:

======================== =================== ===================
errors allowed           written as          reads beginning
                         internally primed   with a terminus,
                                             primer found
======================== =================== ===================
20%                      2.4-4.9% (A: 1.6%)  99.3-100% (A: 99.7%)
15%                      0.5-0.8% (A: 0.6%)  98.6-100% (A: 99.3%)
10%                      0.4-0.8% (A: 0.6%)  98.6-100% (A: 99.0%)
5%                       0.4-0.7% (A: 0.6%)  95.6-98.3% (A: 97.0%)
======================== =================== ===================

From 20% to 15%, five to six times fewer reads are written as internally
primed and the primers of the reads which begin at a segment terminus
are still found; lower values remove almost nothing more and start to
miss those primers. The 2.3 to 4.5% of the reads of influenza B which
have a primer found without beginning at a terminus, at each of these
values, are not explained by the errors allowed.

The window
----------

A match of a primer deep inside a read is not the primer which started
the amplicon: trimming there would remove template. The primer of an
end is therefore accepted only if it begins (left end) or ends (right
end) within ``-w`` bases of that end of the read (default 100: enough
for the barcoding adapters of Oxford Nanopore, 46 bases, and further
flanking bases).

Within the window, the outermost of the best matches of a primer is
taken, and the outermost of the matches of the primers of an end (e.g.
the two forms of a degenerate primer): the primer which
started the amplicon is the one nearest to the end of the read, and a
primer-like sequence further inside is template. Matches of a primer
between the two end primers are counted (tag ``ni``), not trimmed: they
are the sites at which a primer can anneal, and the junctions of
chimeras.

The adapters
------------

At an end of the read at which no primer is found (the molecule was
broken, or the read begins too far inside the primer), flucut searches
the sequencing adapters of Oxford Nanopore (``--adapters``, default: all
the kits): the native barcoding adapters (``nb``, e.g. SQK-NBD114), the
rapid barcoding adapter (``rbk``, e.g. SQK-RBK114) and the ligation
adapter (``lsk``, e.g. SQK-LSK114), with the sequences of Dorado. The
barcode is searched as 24 Ns, which match any base: any barcode of the
kit is recognised, none is identified (the reads normally come already
demultiplexed). The errors allowed are 20% of the fixed bases of an
adapter (e.g. 4 of the 22 of a native barcoding adapter); an adapter
without a barcode may overhang the read by up to half of its length,
one with a barcode may not (the part left in the read could then be
mostly the barcode, which matches anything). The adapter must lie in
the window of its end; of the adapters found, the innermost is taken
(the barcode adapter, not the ligation adapter before it).

An adapter found is removed with everything outside it, and the part of
the read between the adapters is analyzed again: a primer of which only
a few bases are left is now at an end, next to the adapter, where it can
overhang (up to half of it missing), and is removed as well. In this
second analysis, the primer must lie within 5 bases of the adapter: in
the usual window of the new end, a primer-like sequence of the template
could otherwise be taken for it. The tags ``a5`` and ``a3`` tell which
kit's adapter was removed at the start and at the end of a read.

The search is that of ``src/seq/search/adaptor-search.c``; the adapters are searched only at the ends without a primer,
so the reads with both primers are trimmed as without it.

.. _platform-check:

The platform
------------

The two platforms give reads of different lengths, for physical
reasons. An Illumina instrument reads a fixed number of cycles: no read
is longer than that (151 or 251 bases, at most 301), and most reads have
exactly that length, the others being shorter where an adapter was cut.
A nanopore read is a whole molecule: in a run of the RT-PCR most reads
are whole amplicons of 900 to 2,400 bases, with no common maximum.
flucut therefore looks at the lengths of the first 1000 reads of the
first input file (in the live mode, the first file ready), before
anything else:

- **Illumina**: none is longer than 320 bases, and at least 20% are
  within one base of the longest (reads of a fixed length);
- **nanopore**: at least 1% are longer than 600 bases, which no Illumina
  read is, even two reads of a pair joined end to end;
- otherwise the evidence is weak: *likely Illumina* if none is longer
  than 600 bases, *likely nanopore* if some are; with fewer than 20
  reads, nothing is said.

The read titles and the file names are not used: SRA, ENA and many
pipelines rewrite them.

With ``-p auto`` (the default), the reads are trimmed with the Illumina
settings only if they are clearly Illumina reads, and with the nanopore
settings otherwise. With a platform given, that platform is used; if the
reads are clearly of the other one, flucut stops and says what to pass
(``--no-platform-check`` runs it anyway). Whenever the reads look like
the other platform than the one used, clearly or weakly, a warning is
written and the reports say so.

The thresholds lie in a wide gap between the platforms. On 48 Illumina
files (24 paired runs of influenza A and B, MiSeq and NextSeq) the
longest of the first 1000 reads had 151 or 251 bases and 51 to 100% of
the reads were within one base of it; on 344 nanopore files (MinION and
GridION, R9.4.1 and R10.4.1, 2022 to 2026) the longest had at least
753 bases and at most 1.1% of the reads were within one base of it. On
blocks of 1000 consecutive reads, every Illumina block was called
Illumina and no nanopore block was; 71 of 4,349 nanopore blocks were
weak, all of four runs of random-primed cDNA, which have few reads
longer than 600 bases. With fewer reads the weak calls on nanopore runs
of the RT-PCR become more frequent (1% of blocks of 100 reads), and
change no setting.

Why it matters: on the 24 Illumina runs, the nanopore settings found
the left primer in 1.6 to 38 times more reads than the Illumina
settings, nearly all of them chance matches inside the fragments, where
the reads were cut; they dropped 0.9 to 17% of the reads as shorter than
50 bases, and read no cleavage site in any run (too few reads), where
the Illumina settings read one in every run. On a MiSeq run of
fragments of about 230 bases (SRR29165097), the left primer was found in
1,466,462 reads against 191,206, and 111,440 reads were dropped. On 79
nanopore runs of the RT-PCR, the Illumina settings lost the primers of
both ends of a read in a median of 12% of the reads (0.6 to 82%), behind
the flanks and adapters of whole amplicons, and left those primers in
the reads. Neither shows in the report as anything but a poor library.

The trimming
------------

The removal is by position: the whole span of the primer alignment is
removed, whether or not the bases under it differ from the primer, and
everything outside it.

The mode follows from the references, there is no separate option:

Without ``--references``
   every primer-derived base is removed, tail and conserved terminus
   together. No base of the output comes from a primer, apart from a
   last primer base which the read cannot tell from template (see
   above). The consensus is
   shorter than the segment by the termini (12 and 13 bases): those
   bases would have been the primer's, not measured sequence.

With ``--references``
   the conserved terminus is kept, but only at an end confidently
   classified as a segment terminus; the tail and anything outside the
   primer are removed. This gives complete segment ends while the bases
   of a primer that differ from the template never reach the consensus at
   a putative internal priming site. An end
   that is internally primed, or whose origin cannot be determined
   (cut when unsure), has its whole primer removed
   (:doc:`internal_priming`). The kept terminus bases are those of the
   primer: with the degenerate Uni12 the fourth base is a mix of A and
   G; where the segment differs from the primer (e.g. the 3' end of
   segment 2 of A/Puerto Rico/8/1934, ``CCTTGTTCCTACT``), the primer's
   base is kept.

Reads with nothing left (primer dimers) and reads shorter than ``-m``
bases after the trimming are not written.

Threads
-------

The files are trimmed by ``-j`` worker threads, started for each file:
each thread reads a batch of 1000 reads in turn,
trims it and compresses it with its own objects, and writes it in the
order of the input, waiting for its turn. Each batch is a gzip member of
its own, so that the output file is the same, byte for byte, for any
number of threads. Each thread counts its reads; the counts are summed
at the end of the file.
