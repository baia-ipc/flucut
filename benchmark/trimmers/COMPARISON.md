# flucut versus other trimmers

What flucut does that the other primer and adapter trimmers do not, and
where it does not, the ties and the losses included. Two sources:

- **simulated reads**, where the origin of every base is known: every
  tool configured by `trimmers.py` and tuned on reads of its own
  (`TOOLS.md`), five seeds of two genomes and three kinds of reads, IRMA
  on every trimming, the timings on one machine. Run by
  `/home/baia/prj/flucut/trimmer_comparison/run.sh` with flucut
  `2985bd15` (its README and `results/`; Table 2 and Tables S8-S9 of the
  manuscript);
- **public runs**, measured by `../public_runs/run-real-nanopore.sh` and
  `run-real-illumina.sh` (flucut `d26b9b1`, cutadapt unanchored with
  `-e 0.2`), with the tables in
  `/home/baia/prj/flucut/trimmer_benchmark_runs/tables/`.

flucut appears with its default options (the reads classified against
the built-in references, the conserved termini kept at the terminal
ends), without references (`-r off --virus a`: every primer base
removed) and with the true genome as references (an upper bound).

The artefact is called I351K: an isoleucine read as lysine (ATA as AAA)
at residue 6 of HA2, the start of the fusion peptide, where the Uni12
primer anneals inside the H5 HA; 351 is counted on the HA0 precursor
from the initiator methionine.

## The short answer

For the **codon** of the internal priming site, every tool that removes
the primers gives the template codon, on the simulated reads and on the
public runs: a pipeline which only needs the codon and already runs one
of these tools gets the same answer.

flucut's advantages are:

- **complete segment ends**: with its defaults it is the only
  configuration whose consensus reaches both ends of every segment
  without error, as it keeps the conserved terminus at the ends it
  classifies as terminal;
- **cleaner reads without configuration**: on reads with flanking
  bases, 2.9 to 18 times less template removed than dorado and the
  tuned BBDuk, IRMA-core trimmer and fastplong, and 7.8 to 121 times
  less than tuned cutadapt and Porechop_ABI, with fewer primer bases
  left at the internal site;
- **what it reports**: it detects and measures internal priming; the
  others trim silently.

Where it loses: on reads which begin with the primer, anchored cutadapt
removes less template (but leaves more primer at the internal site);
tuned cutadapt and BBDuk are about twice as fast as flucut with its
defaults.

## On simulated reads

Reads of a circulating H5N1 virus (the near genome) with random flanks,
3,200 reads, median of five seeds (`results/reads_summary.tsv`,
`consensus_summary.tsv`, `timings_summary.tsv` of the comparison):

| configuration | template removed | primer tails kept | flank kept | site kept | consensus: missing at ends, errors | wall s, 32,000 reads |
|---|---|---|---|---|---|---|
| flucut, default | 865 | 111 | 7,980 | 47 | 0, 0 | 4.86 |
| flucut, `-r off --virus a` | 917 | 103 | 7,739 | 47 | 200, 0 | 2.22 |
| BBDuk, windowed, tuned | 2,511 | 106 | 9,887 | 286 | 199, 0 | 2.77 |
| dorado trim | 2,686 | 478 | 12,505 | 87 | 200, 0 | 6.44 |
| IRMA-core trimmer, tuned | 4,241 | 99 | 9,208 | 282 | 204, 0 | 6.13 |
| fastplong, tuned | 9,531 | 310 | 13,399 | 189 | 199, 0 | 8.86 |
| Porechop_ABI, tuned | 65,914 | 944 | 15,185 | 212 | 198, 0 | 9.27 |
| cutadapt, unanchored, tuned | 95,386 | 758 | 16,530 | 319 | 199, 0 | 2.55 |
| fastp | 192,237 | 19,461 | 85,570 | 1,680 | 0, 373 | 117.87 |
| iVar (true genome) | 185 | 0 | 96 | 1,833 | 200, 0 | 12.87 |
| samtools ampliconclip (true genome) | 132 | 0 | 98 | 1,833 | 200, 0 | 12.36 |

The untrimmed reads have 2,687 primer bases at the internal site;
template removed includes the template of reads not written.

## Per tool

### cutadapt

- Tuned unanchored (`-e 0.15 -O 9` on reads with flanks), it removes
  95,386 template bases of the near genome, almost all in PA: the PA of
  this virus carries `AGCAAATGCAGG` (position 1,483), one mismatch from
  Uni12, and cutadapt cuts every full-length PA read there. On the far
  genome, which lacks it, it removes 4,869 (flucut 626). With `-e 0.2`,
  as in the earlier comparison: 227,647 and 97,170.
- **Where cutadapt is as good or better:** anchored, on reads which
  begin with the primer, it removes fewer template bases than flucut
  (168 against 1,056 on the near genome, 183 against 782 on the far),
  but leaves 108 and 103 primer bases at the internal site against 17
  and 22. It is about twice as fast (2.55 s against 4.86 s; 0.77 s
  anchored). On reads with flanks the anchored forms remove almost no
  primer, whatever their parameters.

### BBDuk

- k-mer matching of the primers at the read ends, two passes.
- **flucut's advantage:** windowed and tuned, BBDuk removes 2.9 to 4.0
  times as many template bases as flucut on reads with flanks and
  leaves six times as many primer bases at the internal site (286
  against 47); it uses 449 to 572 MB of memory against about 100 MB.
- **Where BBDuk is as good or better:** time (2.77 s against 4.86 s).

### IRMA-core trimmer

- The trimmer of IRMA-core: the primers as k-mers, within a window.
- As shipped in MIRA-NF (window 40) it leaves most primers in reads with
  flanks (1,225 site bases; consensus with 348 errors at the ends).
  Tuned (window 60, k-mer 7, no mismatch on reads with flanks) it
  removes 4,241 template bases and leaves 282 site bases.
- **Where it is as good or better:** memory (12 MB).

### dorado trim

- dorado 2.1.2, the primers as custom primers; on barcoded reads
  `dorado demux` first. 2,686 template bases removed (near genome),
  87 site bases left; on barcoded reads it removes the adapters with
  the barcodes (364 to 400 flank bases left, flucut 879 to 1,061).
  dorado also demultiplexes; flucut does not.

### Barbell

- Barcoded reads only. It removes 1,917 to 2,200 template bases
  (flucut 70 to 107) and leaves 5,739 to 5,904 flank bases; it leaves
  the fewest bases at the internal site of the tools which do not map
  (10 to 15, flucut 48 to 53). `--use-extended` gives the same reads on
  these simulations. For reads which are not yet demultiplexed Barbell
  is the tool; flucut expects demultiplexed reads.

### Porechop_ABI

- The primers given as custom adapters. With its defaults it leaves most
  primers in; tuned (end threshold 60, no splitting on reads with
  flanks) it removes 65,914 to 75,707 template bases.

### fastp and fastplong

- fastp trims an adapter at the 3' end with every base after it and
  cannot remove a primer at the 5' end: given the primers as they are
  read at the 3' end, it leaves most of them, and it took 118 s for
  32,000 reads. fastplong, tuned (distance 0.2, no extension, no
  splitting), removes 9,531 template bases; with its defaults it splits
  reads at primer-like sequences and removes far more.

### iVar and samtools ampliconclip

- Both map the reads and clip primer intervals given in a BED file;
  here they were given the true genome (upper bounds).
- **flucut's advantage:** the intervals are at the segment ends only, so
  the footprint of internal priming stays (1,833 of 2,687 site bases);
  they need a reference, a mapping and a BED file, and took 12 to 13 s.
- **Where they are as good or better:** at the true ends they are the
  most precise (no primer tail left, 132 to 185 template bases removed).

## On public runs

At the internal priming site a trimmer should keep the reads of
amplicons started upstream, which show the template codon ATA, and
leave no read which starts at the site with the primer codon AAA.
Reads over the codon in three Nanopore runs
(`tables/public_site_reads.tsv`; template reads kept / reads with the
primer codon left):

| tool | SRR36760543 (869 / 1745) | SRR36760506 (1341 / 3009) | SRR36760520 (611 / 9208) |
|---|---|---|---|
| flucut, default | 870 / 0 | 1356 / 0 | 611 / 0 |
| flucut `-r off` | 869 / 36 | 1343 / 101 | 610 / 274 |
| cutadapt, not anchored, `-e 0.2` | 632 / 6 | 932 / 21 | 482 / 30 |
| BBDuk | 865 / 147 | 1334 / 243 | 610 / 787 |
| IRMA-core trimmer | 869 / 190 | 1341 / 304 | 611 / 1033 |

(The reads with the primer codon are those starting at the site and
those starting elsewhere, summed. flucut can show a few more template
reads than the untrimmed reads, as a read cut at the right place maps
from further upstream.) flucut with references is the only tool clean
on both counts. The comparators were not tuned for these runs.

## Features no other tool here has

- **Detection and report of internal priming.** With references (the
  default), flucut classifies each read end as terminal or internally
  primed, reports the sites and their reads, and draws the coverage of
  each segment by read origin. On three public Nanopore runs it found
  12.2, 13.1 and 45.1% of the located 5' ends internally primed, the
  largest sites in the HA around the I351K codon, and further sites in
  PB1, PB2 and PA. This needs complete segments as references, with
  the untranslated regions.
- **Complete segment ends** (above): the conserved terminus is kept at
  the ends classified as terminal and the whole primer removed
  elsewhere; its terminal bases are those of the primers (1 ambiguous
  base per segment, the degenerate base of Uni12).
- **Reads with several amplicons are split.**
- **Built for the protocol:** the primers and schemes are built in; one
  command, no primer file.
- **One output per sample ready for IRMA**, an HTML report and a JSON
  summary, tags on each read, and a live mode which follows a run.

## Time and memory

32,000 simulated reads (the near genome, random flanks), four threads
where the tool has an option for it, confined to the four quietest
processors of a 64-core machine, five rounds (all within 3%), no
measurement disturbed by other programs (`timings/` of the comparison):

| configuration | wall s | CPU s | peak MB |
|---|---|---|---|
| cutadapt, anchored | 0.77 | 1.94 | 41 |
| flucut, `-r off --virus a` | 2.22 | 4.99 | 73 |
| cutadapt, unanchored, tuned | 2.55 | 8.98 | 43 |
| BBDuk, windowed, tuned | 2.77 | 7.48 | 457 |
| flucut, true genome as references | 2.89 | 6.56 | 95 |
| flucut, default | 4.86 | 9.07 | 110 |
| IRMA-core trimmer, tuned (one thread) | 6.13 | 6.30 | 12 |
| dorado trim | 6.44 | 10.90 | 519 |
| fastplong, tuned | 8.86 | 29.65 | 200 |
| Porechop_ABI, tuned | 9.27 | 21.47 | 246 |
| minimap2 + samtools ampliconclip | 12.36 | 23.75 | 124 |
| minimap2 + iVar | 12.87 | 24.22 | 124 |
| fastp | 117.87 | 123.08 | 1293 |
| Barbell (barcoded reads, far genome) | 8.04 | 11.00 | 68 |

Most of the time of flucut with its defaults is the classification
against the 168 built-in references: 2.2 s without references, 2.9 s
with the 8 segments of the true genome.

## Caveats

- Simulated reads follow a read model whose parameters are choices; only
  the HA site is internally primed in them.
- The comparators were tuned on simulated reads of the same model; a
  laboratory tuning on its own data may do better or worse.
- The public runs are three Nanopore runs of one project and one
  Illumina run, all H5N1, trimmed by the comparators untuned.
