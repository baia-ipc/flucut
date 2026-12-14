The HA cleavage site
====================

What it is
----------

The haemagglutinin is made as one protein and cut in two, HA1 and HA2,
before the virus can fuse with a cell. The residues at the cut are the
*cleavage site*. In the highly pathogenic avian H5 and H7 viruses it is
a run of basic residues (arginine R, lysine K), for example
``PQRERRRKR``; in the low pathogenic ones a single one, for example
``PQRETR``. Several basic residues are the genotypic standard for high
pathogenicity in the WOAH Manual (chapter 3.3.4), so a consensus which
is wrong there can lead to the wrong classification.

The run of basic residues is encoded by an A/G-rich stretch of the
segment. Low-complexity sequence of that kind is where sequencing reads
most often gain or lose a base, and an assembler working from few reads
writes such an error into the consensus. The reading frames of HA1 and
HA2 then differ and the site reads as nonsense, or, with three bases too
many, the run of basic residues is one residue longer than it should be
while the frame still looks intact.

flucut reports what the **reads** carry at the site, and how many of
them agree. It is not an assembly and does not replace one: it says what
the data supports before any consensus is built, and whether the
consensus that follows can be trusted there.

How flucut reads it
-------------------

HA2 begins directly after the cleavage site with the fusion peptide,
which every haemagglutinin has and which lies outside the
low-complexity stretch. It reads ``GLFGAIAG`` in most of them,
``GIFGAIAG`` in the H3 of horses and pigs, ``GLLGAIAG`` in some others
and ``GFFGAIAG`` in influenza B, so flucut looks for the pattern
``G..GAIAG``, leaving the two residues which vary free. It occurs
exactly once in each HA reference flucut ships, so the anchor cannot be
found in the wrong place in a read. Where it is not found in a
reference, it is because the peptide is absent, never because its
placement is ambiguous.

The sixth position is the isoleucine which internal priming by the
Uni12 primer turns into a lysine (HA2 I6K, which is HA0 I351K, see
:doc:`internal_priming`); a lysine there, spelled ``AAA``, is found in
published sequences of several subtypes. A pattern accepting a lysine
there would read a cleavage site from a sequence whose fusion peptide
is a primer.

flucut takes those 24 bases of the HA reference as an *anchor*, finds the anchor inside each read (in
both orientations, with the error allowance of the probes), and reads
the 60 bases (20 residues) immediately before the match, as the read
carries them. A read counts only if it carries all 60. The width is
``site_nt`` in ``metadata/markers.yaml``; the motifs OFFLU lists are up
to 17 residues long, so the 20 hold the longest of them.

Because the anchor sits directly beside the site, an insertion or a
deletion anywhere else in the read cannot shift what is read out of
frame. Nothing is mapped and nothing is assembled: one search of the
24-base anchor in each read is enough, so the site is reported while
the run is still sequencing.

flucut also reports the fusion peptide itself, as the reads carry it
where the anchor matched. It costs nothing, since those bases are
already in hand, and it answers two questions the site alone cannot: the
peptide is conserved, so reads which agree on it but not on the site
have a genuinely hard site, while reads agreeing on neither have an
anchor matching reads it should not; and a sample whose own fusion
peptide differs from its reference's belongs to a lineage that reference
does not represent.

The reads are counted by the **residues** they carry, not by the bases.
The residues are what the genotypic classification rests on, and the reads agree on them far more
often than on the spelling, which differs by a base wherever a read has
an error.

Which reads it reads
--------------------

What reaches the site differs between the platforms:

* with ``-p nanopore`` (the default), a read covers the whole amplicon,
  and it reaches the site only when its amplicon started at a segment
  end. The internally primed reads begin just after the site, because
  the Uni12-like site lies a few bases after it, and the genomes with an
  internal deletion have removed that part of the segment. flucut
  therefore reads the site from the **5' terminal reads** located on an HA
  reference of the sample (not from the reads internally primed at
  their 3' end, which end with the primer's bases). A sample can keep
  several HA references as close as the chosen one, and its reads are
  spread over them: each read is searched with the anchor of the HA
  reference it lies on, or with that of the chosen reference when its
  own has no anchor.
* with ``-p illumina``, a read is a fragment of an amplicon. A fragment
  which covers the site carries no primer, so it has no category and is
  not located at all. flucut therefore searches **every read** with the
  anchor of the chosen HA reference, and the anchor itself says which
  ones cover the site. The anchor is searched as bases, with errors
  allowed, so a read of another gene can match it by chance; a read is
  counted only if its bases at the anchor code for the fusion peptide, but
  for one residue.
* with either platform, every read is compared with the site of the HA
  reference chosen for the sample, the one its HA row in the report
  names.

How far to trust it
-------------------

The verdict rests on the reads over the site: *do enough of them agree?*
The share of the reads carrying the majority residues over the whole
site, the 20 residues, is the **support**.

Beside the anchor, on the HA2 side, lie two windows of the same width as
the site, taken from the same reads, where HA2 is ordinary coding
sequence. The share of reads agreeing there is the **control support**.
It is reported beside the site and does not decide the verdict: it tells
a site the reads cannot resolve (high in the control, low at the site)
from reads that agree nowhere, which are too noisy, or hold more than one
virus, for a claim about any position.

.. list-table::
   :header-rows: 1

   * - measured
     - needed to be firm
   * - reads over the site
     - 40
   * - support at the site
     - 0.45

The verdict is one of

``firm``
   enough reads, enough of them agree at the site, and they read like the
   reference of the sample.

``confirm``
   one of those fails. The residues are still reported, with the reason.
   Confirm before interpreting the motif.

``too few reads``
   fewer than 40 reads reach the site; nothing is said about it.

Neither threshold names a platform or a chemistry. The chemistry is
still read from the basecalling model in the read titles
(``dna_r10.4.1_…``, ``dna_r9.4.1_…``) and reported, because it is worth
knowing, but it decides nothing. A bad flow cell, or a chemistry that
does not exist yet, is judged on the reads in front of it rather than on
a label.

A read has to carry all 60 bases before the anchor to count. In
Illumina data, where a read is a fragment of an amplicon, fewer reads do,
so a sample with few fragments reaching the site can fall under the floor
of 40 reads.

The thresholds are the numbers of one laboratory's runs and are a
starting point: a laboratory whose runs differ should look at what its
own clean samples reach before trusting the line between ``firm`` and
``confirm``. Everything reported beside the verdict — the residues, the
reads behind them, both supports and the other sites found — does not
depend on them.

Two numbers beside the majority are often more useful than it:

* the share of the reads whose **own** site is multibasic, whatever its
  spelling. The reads can disagree on the exact residues and still agree
  that the site is multibasic, which is what the genotypic classification as
  high pathogenicity turns on;
* the **other sites** found in the same reads. The fusion peptide is the
  same in every subtype, so the anchor finds the site of every
  haemagglutinin in the sample. A barcode holding the reads of more than
  one of them shows two sites with substantial shares; when the majority
  does not read like the HA reference chosen for that sample, flucut
  says so and never calls the result firm.

How many sites the reads hold is the number of **supported sites**: the
residues carried by at least 10% of the reads (and at least 2 reads).
The number of distinct residues seen in the reads (``distinct_sites`` in
the JSON summary) and of distinct spellings (``distinct_motifs``) is not
that: a read with an error has a reading of its own, so both count the
errors of single reads and are large in nearly every sample. Why the
share is 10% is explained in :ref:`cleavage-supported-sites`.

.. _cleavage-listed:

The list of OFFLU
-----------------

The WOAH Manual takes a motif identical to a previously reported high
pathogenicity motif as the genotypic standard for HPAI, and OFFLU keeps
the table of the motifs reported for the H5 and H7 haemagglutinin
(*Influenza A Cleavage Sites*, version 4 January 2022,
https://offlu.org/publications/influenza-a-cleavage-sites-2/). flucut
carries the motifs of its three tables in ``metadata/cleavage_motifs.yaml``
and says which of them the reads carry.

The listed motifs are up to 17 residues long and the site has 20, so the
site holds the longest of them with the residues upstream of it. The most
frequent residues of the site are compared with the list: a listed motif
matches when they end with it, the longest first. Only an H5 or an H7 is
compared; for another subtype the
status is ``not_applicable``. The result is the object ``listed_motif`` of
``cleavage_site`` in ``flucut_summary.json`` (``docs/json_summary.md``) and
two rows of the card of the HTML report. The ``status`` is

``listed_high``
   the motif is listed, and every row that lists it is a highly
   pathogenic virus;
``listed_low``
   the motif is listed, and every row that lists it is a low pathogenic
   virus;
``listed_both``
   the motif is listed with both phenotypes (a motif of a low pathogenic
   virus and of a highly pathogenic one, or listed as LP/HP);
``not_listed``
   it is in no row. OFFLU asks that a site with more than one basic
   residue, or with an insertion, which is not listed goes to a
   reference laboratory; ``basic_run`` is the number of basic residues
   before the cleavage;
``not_read``
   no read carries the whole site;
``not_applicable``
   the haemagglutinin is not an H5 or an H7.

The status does not change the verdict. For a listed motif the report
also names the viruses or clades
the list gives it for (a motif may be listed for several, as ``PQRERRRKR``
for the clades 2.3.1, 2.3.2 and 2.3.3 of H5N1), with LP or HP beside each
when the rows differ, and the tables of the document; the JSON summary has
one entry for each row. The list is a table of 2022: a motif reported later
is not listed until the file is updated.

Where it is reported
--------------------

In the HTML report and the dashboard, as a card in each sample and as a
column of the table of the HA in all samples; in ``summary.tsv`` as the
columns ``cleavage_site``, ``cleavage_reads``, ``cleavage_support``,
``cleavage_multibasic`` and ``cleavage_verdict``; and in
``flucut_summary.json`` as the ``cleavage_site`` object of each section.

It needs references, so it is not reported with ``-r off``, and it needs
an HA reference which contains the fusion peptide. A reference which is
a coding sequence is enough, as the site lies inside the reading frame.

How this compares with other tools
----------------------------------

Several tools report the cleavage site, and all of them read it from an
assembled consensus: nf-flu counts basic residues in the consensus
annotated by VADR and labels the sample LPAI or HPAI; the Nextstrain
avian-flu workflow finds ``GLFG`` in the HA alignment and translates the
bases before it; the Nextclade A(H5) datasets flag a fixed window of HA
residues as polybasic when it holds four or more R or K. None of them
reports how many reads support the call. IRMA, GenoFLU, LABEL, INSaFLU
and FluMut do not report the site at all.

The idea of finding the site by the fusion peptide that follows it is
not new — the Nextstrain script does the same — and what flucut adds is
to do it one read at a time, before an assembly exists, and to say how
many reads agree.

The nearest work takes the opposite route. DeGenRESOLVE repairs the
consensus itself, adjudicating the indels a variant caller proposes by
depth, by the fraction of reads behind them, and by a frame test. Its
stated limit is where this check begins: its result is a dominant
consensus, not a record of what the reads disagreed about. The two are
complementary.

The comparison is given in full, with references, in
:ref:`cleavage-other-tools`.

What it is not
--------------

It does not assign a pathotype. A motif identical to a previously
reported HPAI motif supports a genotypic classification as HPAI; a new
motif must be tested in vivo (intravenous pathogenicity index) and an
ambiguous one is interpreted by a WOAH or FAO reference laboratory (WOAH
Manual 3.3.4). flucut reports the motif and the support of the reads,
and says whether the motif is one of those OFFLU lists (:ref:`cleavage-listed`);
it says nothing more of the virus.

It does not correct a consensus. A majority over reads which gain and
lose bases in this stretch is itself biased towards losing them, so a
site supported by few reads is a reason to confirm it, not an answer.

It reads twenty residues before the fusion peptide. That covers the basic
run of every reference flucut ships and the longest motif of the list of
OFFLU (17 residues); a site longer than twenty is cut at its beginning.
A read has to be right in all 20 residues to agree with the others, so
the support at the site is lower than it would be over fewer residues.

It does not assign a clade. The site and the clade are read in different
ways and at different moments: the site from single reads beside the
fusion peptide, before assembly; the clade from a near-complete
haemagglutinin, after it. Assemble and then run a clade classifier on
the consensus — Nextclade with an avian A(H5) dataset, or LABEL, which
IRMA ships. :doc:`markers` says more about why the boundary is drawn
there.

Example
-------

.. code-block:: text

   HA cleavage site

   KLVLATGLRNSPQRERRRKR ✓ firm   · multibasic

   reads it was read from        6,977 of 9,588 searched
   reads with these residues     4,524 (64.8%)
   sites in at least 10% of the reads  1
   reads with a multibasic site  92.3%
   reads agreeing beside the site 87.7% of 13,410
   chemistry                     R10
   fusion peptide in the reads   GLFGAIAG (99.1% of 6,977)
   reference: site and peptide   KLVLATGLRNSPLREKRRKR, GLFGAIAG

A sample holding the reads of a second haemagglutinin instead reads

.. code-block:: text

   HA cleavage site

   KLVLATGLRNSPNVPSRSSR ! confirm · monobasic

   reads it was read from        65 of 950 searched
   reads with these residues     41 (63.1%)
   sites in at least 10% of the reads  2
   reads with a multibasic site  30.8%
   reads agreeing beside the site 61.7% of 128
   chemistry                     R10
   fusion peptide in the reads   GLFGAIAG (96.9% of 65)
   reference: site and peptide   KLVLATGLRNSPLREKRRKR, GLFGAIAG

   the 5 most frequent sites in these reads
     KLVLATGLRNSPNVPSRSSR  41  63.1%  monobasic
     KLVLATGLRNSPQKERRRKR   9  13.8%  multibasic
     KLVLATGLRNSPLRERRRKR   3   4.6%  multibasic
     …

   Most of the reads do not read like the reference of this sample
   (KLVLATGLRNSPLREKRRKR): it holds the reads of more than one haemagglutinin, and
   the site above is not necessarily the one of its own virus.

Design notes
------------

This part is for readers who want to know why the rules are what they
are, what other tools do, or where the code is.

.. _cleavage-thresholds:

Why these thresholds
....................

The two floors of the table above (40 reads, 0.45 at the site) are the
defaults of a ``firm`` verdict. They were set from the reads of runs of
one laboratory and one protocol (the 104 Nanopore samples of its
dataset), run through flucut and compared with the consensus IRMA builds
from the same reads: a sample whose consensus reads HA1 and HA2 in
different frames at the site (12 of the 104) should not be called firm.
The reasoning:

* **The site is 20 residues, so the support is lower than it would be
  over fewer.** A read agrees with the majority only if all 20 residues
  are the same, so a read with an error anywhere in the 60 bases counts
  against it. The 20 residues are what the list of OFFLU is compared
  with, and what holds a long site with its upstream residues.
* **The control support is reported and not judged.** On the 104 samples
  it separates the chemistries by itself (R9: 0.10 to 0.30; R10: 0.31 to
  0.85), but it adds nothing to the verdict: no sample is held back from
  ``firm`` by a control floor alone, and the control floor fitted on a
  grid from 0 to 0.95 is 0 in every one of the 5 folds of whole runs and
  in every one of the 37 leave-one-run-out folds. The support at the site
  already catches the samples it would.
* **The support at the site is not divided by the control support.**
  Dividing the agreement at the site by the agreement in the controls,
  so that each sample calibrates itself, looks natural and is worse. The
  samples which fail are not samples where the site is unusually hard;
  they are samples that are thin, or hold two viruses, and that degrades
  the control as much as the site, so the quotient cancels much of the
  signal.
* **The two floors overlap.** The read count and the support at the site
  guard against different failures (too few reads; reads which disagree
  at the site), and a sample kept from ``firm`` by one is often kept from
  it by the other as well, so the two are not separately identified by
  the data. Judged by thresholds fitted without its own run (whole
  sequencing runs are split, because errors cluster by run), the rule
  calls 3 of the 12 frameshifted samples firm and 75 of the other 92;
  fitted on all 104 and judged on them, none of the 12 and 73 of the 92.
  The second pair is a fit, not a performance.

The measurements are in ``results/studies/cleavage_site_verdicts/`` and the
study is described in ``manuscript-preparatory-work/study-result-summaries/h5_cleavage_site.md`` of
the project.

.. _cleavage-supported-sites:

Why 10% for a supported site
............................

A site is *supported* when at least 10% of the reads carry it
(``CLEAVAGE_MIN_SITE_SHARE``) and at least 2 reads do
(``CLEAVAGE_MIN_SITE_READS``). A lower share counts errors: an error of
one residue of the site (the first residue wrong, say) recurs in the
same sample in a few per cent of the reads, so at 1% almost every sample
shows several sites and the number says nothing about how many
haemagglutinins are present. At 10% most samples have one site. Where a
second remains it is as often a recurring read error beside the same
multibasic majority (``KRERRRKR`` beside ``QRERRRKR``, say) as a second
virus. The number is therefore a reading aid: it picks out the samples
worth looking at, and the sites and their reads, in ``sites``, decide
which it is.

What a ``firm`` verdict claims
..............................

A ``firm`` verdict is a claim that the reads support the reading, not a
promise that a consensus built afterwards will agree with it. A
consensus can be wrong at the site where the reads are not, and the rule
does not call that: in such a sample the residues flucut reads are a
plain multibasic site and the right ones.

What ``multibasic`` means here
..............................

``multibasic`` means that the last residue of the site is R or K and at
least four of the last six are: a reading aid, not the definition used
by any authority. Other work uses other rules, for example the pattern
``(R|K)[^RKH](R|K)``.

.. _cleavage-other-tools:

Other tools, in full
....................

Every tool below derives the site from an assembled consensus; none of
them reads it from the reads or reports how many reads support it.

.. list-table::
   :header-rows: 1
   :widths: 18 22 50 10

   * - tool
     - input it uses for the site
     - how it calls the site
     - read support?
   * - `nf-flu <https://github.com/CFIA-NCFAD/nf-flu>`__ (CFIA/PHAC)
     - its own consensus, annotated by VADR
     - residue -4 must be R or K, then counts R/K backwards, tolerating
       one non-basic residue: 1 basic = monobasic/LPAI, 2 = multibasic
       LP/HP, 3 or more = multibasic/HPAI
     - no
   * - `Nextstrain avian-flu <https://github.com/nextstrain/avian-flu>`__
     - the HA alignment of consensus sequences
     - finds ``GLFG``, takes the 12 bases before it and translates
       them; calls the motif present when R at 1 and 4 and R or K at 3
     - no
   * - `Nextclade <https://doi.org/10.1093/ve/veaf058>`__ A(H5) datasets
     - consensus FASTA
     - a fixed window of HA residues 341-346; 4 or more R/K is flagged
       polybasic
     - no (only its general QC)
   * - `VADR <https://github.com/ncbi/vadr>`__
     - FASTA
     - annotates the cleavage-site feature; makes no call
     - no
   * - `IRMA <https://doi.org/10.1186/s12864-016-3030-6>`__,
       `GenoFLU <https://github.com/USDA-VS/GenoFLU>`__,
       `LABEL <https://doi.org/10.1371/journal.pone.0086921>`__,
       `INSaFLU <https://doi.org/10.1186/s13073-024-01334-3>`__,
       `FluMut <https://doi.org/10.1093/ve/veaf011>`__,
       EPI2ME ``wf-flu``
     - -
     - do not report the site at all
     - -

Two of them are worth reading beside this one. **Nextstrain's script
anchors on the fusion peptide**, exactly as flucut does, and translates
the bases before it; flucut applies the idea to the reads, one at a
time, and counts how many of them agree.

`DeGenRESOLVE <https://doi.org/10.1002/2211-5463.70371>`__ (2026) is the
nearest work. It repairs the consensus, adjudicating the indels a
variant caller proposes by depth, by the fraction of reads supporting
them, and by a frame test over groups of indels within 12 bases. On
eight isolates it recovered the site in seven against three to seven for
the other tools it compared. Its own stated limit is where this check
begins: the result is "a dominant consensus, not a record of
within-sample variation", and an ambiguity survives only when the minor
allele is above about 40%. One mends the consensus, the other says what
the reads said before there was one. It also measures what is at stake:
without indel calling, the cleavage site was wrong in all five of its
isolates whose site differs in length from the reference, and the errors
ran both ways. Three highly pathogenic H7 viruses were given a
**monobasic** site, a low pathogenicity H5 a polybasic one. A wrong site
can lead to a wrong classification, not only to a wrong base.

`Ratcliff et al. 2024 <https://doi.org/10.1128/spectrum.01880-24>`__
make the same point for Nanopore chemistry: they found the correct motif
in 60% of R9 samples against 90% of R10, with every R9 indel causing a
frameshift which "could result in incorrectly classified virulence with
automated pipelines". They read the motif from a Sanger consensus, with
the pattern ``(R|K)[^RKH](R|K)``, and list minor variants as not
addressed.

In the WOAH Manual the cleavage site is determined by sequencing and
compared with the OFFLU list of reported motifs; an initial Sanger result
for a low pathogenicity H5 or H7 virus is confirmed by inoculation of
birds or by deep sequencing of at least 1000 reads. Not confirmed: whether FluSurver
reports the site, and whether BV-BRC annotates it.

In the code
...........

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - file
     - what it holds
   * - ``ext/libcbaia/src/seq/codons.h``, ``.c``
     - the genetic code: translation, and finding a peptide in a sequence
   * - ``src/seq/search/anchor-site.h``, ``.c``
     - an anchor: building it from a reference, finding it in a read,
       reading the bases beside it. Not specific to this site
   * - ``src/seq/markers/cleavage-site.h``, ``.c``
     - the anchors of the HA references, and how the residues of a site
       read
   * - ``src/analysis/cleavage-counts.h``, ``.c``
     - the motifs counted over the reads of a sample, and what they say
   * - ``src/core/trimmer.c``
     - which reads are read, per platform (``read_cleavage_site()``)
   * - ``src/analysis/counter.c``, ``src/analysis/counter-save.c``
     - the motifs of a group of input files, merged over the threads and
       saved for ``--resume``
