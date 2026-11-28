# Results

## 2026-11-28: where the primer ends and the template begins

At equal cost, the alignment of a primer to a read end now ends at the
outermost position (methods A7): a base the read cannot tell from
template is kept, where it was removed by an extension of the end
inwards. Measured with flucut `811863c6` (before) and `f23bc6cd` (the
change, and probes of Ns no longer located), both with their defaults,
by `/home/baia/prj/flucut/primer_boundary/run.sh` (README there: every
table, and the reads in each class).

Simulated reads, 3200 per set; "now": bases kept by the change only, or
by the earlier build only (by the truth of `simulate.py`):

| reads | template removed | of it one base at a primer edge | template kept now | template lost now | primer bases kept now (among the last three of the primer) | internal site kept |
|---|---|---|---|---|---|---|
| 1% errors | 550 → 547 | 5 → 2 | 3 | 0 | 4 (4) | 1 → 5 |
| 2% | 742 → 733 | 13 → 4 | 9 | 0 | 9 (8) | 11 → 20 |
| 4% | 440 → 428 | 24 → 12 | 12 | 0 | 10 (10) | 23 → 28 |
| 8% | 3846 → 3726 | 123 → 47 | 120 | 0 | 128 (127) | 54 → 82 |
| 12% | 5993 → 5686 | 257 → 79 | 307 | 0 | 318 (300) | 101 → 125 |
| barcoded | 136 → 111 | 37 → 14 | 25 | 0 | 29 (29) | 44 → 55 |
| joined amplicons | 695 → 667 | 39 → 11 | 28 | 0 | 26 (26) | 28 → 39 |
| MBTuni primers | 42 → 12 | 38 → 12 | 30 | 0 | 28 (28) | 21 → 35 |
| Opti1 primers | 42 → 12 | 38 → 12 | 30 | 0 | 28 (28) | 21 → 35 |
| Uni-12/Inf primers | 34 → 13 | 30 → 9 | 21 | 0 | 30 (30) | 2 → 20 |

No read loses a template base. The template bases kept and the primer
bases kept are about as many: the outermost end keeps a primer base with
an error where the innermost removes a template base. The primer bases
are the last of the primer, which match the template where it anneals
(the "internal site kept" gained are of that kind: the last bases of
Uni12 at the I351K site, equal to the template there). Most of the
template still removed at 4% is not at the boundary: 405 bases in 6
reads cut about 70 bases too deep (`docs/further-developments.md`). In
0 to 50 ends of 6400, the probe, which now begins one base further out,
is no longer located and a terminal end becomes unknown (0 to 32 the
reverse): its terminus is removed.

54 sequenced runs (the protocol-variation set and the four public runs
of this benchmark; 19.9 million reads; bases classed by an alignment of
the termini independent of flucut): 150,909 reads without N change by 1
to 3 bases, all of them keeping more (52,757 template bases, none lost).
49 reads without N lose template (1,101 bases), 47 of them in changes of
more than 3 bases which follow from the end of the primer (a junction
of an internal deletion, a chance primer match at the edge of the
window), against 2,196 template bases kept in such changes. The larger
changes are otherwise reads of Ns, in which a primer matches anywhere:
reads of 35 Ns are no longer written, Ns at read ends are cut. The
reads called internally primed are 1,174,623 instead of 1,174,641.

Against the trimming of the default scheme before `-s auto` (flucut
`5fe179a0`; `primer_scheme_choice/`), the reads of the tailed protocols
that lose template bases with `-s auto`, most of them one base where the
tailed primer of the protocol took a template base, become 98 instead of
435 (MBTuni, 10 runs), 289 instead of 6,184 (Opti1) and 184 instead of
548 (Uni-12/Inf); those losing exactly one base 0, 13 and 4 instead of
316, 5,667 and 235. In the Opti1 run SRR37040770, 22 reads instead of
1,306.

## 2026-11-28: reads of a second HA or NA subtype, in the report

flucut reports, for the HA and the NA of a sample, the reads of a
second subtype among the reads its references are chosen from
(`src/analysis/subtype-reads.h`; HTML report and JSON summary): the reads with
several voting probes which all vote for references of another subtype
than the leading one, beyond the number expected if each probe voted
independently of its read. The references of one subtype are counted
together, by H or N number. A remark is made when that excess is at
least 2.5 reads (3 reads where none is expected) and at least 1% of
the reads counted.

Measured with the built-in set of 136 records and flucut commit
e872d2b (`benchmark/reference_choice/README.md`, "Mixed samples";
`/home/baia/prj/flucut/mixed_sample_evaluation/`): 102 samples of one
strain (17 genomes, error rates 4, 8 and 12%, two seeds) and 270 mixes
(9 pairs, the minor strain at 50, 10, 5, 2 and 1% of the reads), in
four series: 800, 3200 and 32,000 reads per sample, and 32,000 reads
of which 40 of the NA, where a segment with too few votes makes flucut
count the probes of 20,000 reads instead of 2000.

### Samples with one subtype in the gene: no remark

The 102 samples of one strain and the mixes whose two strains share the
subtype of that gene (the control pair of two H5N1 of one clade, and
for the NA also the swine pair, both N2):

| series | gene | samples | reads with several voting probes (median) | most reads of a second subtype | highest excess | above the threshold |
|---|---|---|---|---|---|---|
| 800 reads | HA | 132 | 96 | 1 | 1.0 | 0 |
| | NA | 162 | 91 | 1 | 1.0 | 0 |
| 3200 reads | HA | 132 | 242 | 1 | 0.9 | 0 |
| | NA | 162 | 227 | 0 | 0.0 | 0 |
| 32,000 reads | HA | 132 | 250 | 1 | 0.5 | 0 |
| | NA | 162 | 231 | 0 | 0.0 | 0 |
| 32,000, scarce NA | HA | 132 | 2718 | 7 | 2.4 | 0 |
| | NA | 162 | 22 | 1 | 1.0 | 0 |

The 7 reads of the fourth series are why the rule has a share as well
as a number of reads: with 2700 reads counted instead of 240, a few
reads of another subtype are ordinary.

### Mixes: the runs remarked, with the right second subtype

Each cell is the runs (error rates and seeds) above the threshold, of
48 for the HA (8 pairs of different HA subtypes) and 42 for the NA (7
pairs of different NA subtypes):

| series | gene | 50% | 10% | 5% | 2% | 1% |
|---|---|---|---|---|---|---|
| 800 reads | HA | 48 | 48 | 44 | 0 | 0 |
| | NA | 42 | 42 | 38 | 0 | 0 |
| 3200 reads | HA | 48 | 48 | 48 | 40 | 18 |
| | NA | 42 | 42 | 42 | 35 | 12 |
| 32,000 reads | HA | 48 | 48 | 48 | 35 | 14 |
| | NA | 42 | 42 | 42 | 30 | 10 |
| 32,000, scarce NA | HA | 48 | 48 | 48 | 48 | 9 |
| | NA | 41 | 20 | 0 | 0 | 0 |

- A second subtype at 5% of the reads is remarked in every sample of
  3200 reads or more, in the HA and in the NA alike; at 2% in three
  samples of four, at 1% in one of three.
- 3200 and 32,000 reads give the same, because the same first 2000
  reads are counted. What limits the smallest fraction seen is the
  reads counted: at 1% of 3200 reads, the HA of the minor strain has
  four reads in the sample and two or three among those counted, under
  the 3 the rule asks for.
- Counting 20,000 reads (fourth series) makes 2% certain in the HA (48
  of 48) and leaves 1% at the share threshold. Its NA, with 25 reads
  counted, sees only a second subtype at 10% or more, and that in half
  the runs: a gene with few reads says little.
- The two H5N1 of one clade are never remarked, at any fraction: two
  viruses of one subtype are not told apart.
- By pair, at 3200 reads (the runs remarked, of 6 per cell):

| major | minor | minor fraction | HA | NA |
|---|---|---|---|---|
| ny04_h3n2 | vn12_h5n1 | 50% | 6/6 | 6/6 |
| ny04_h3n2 | vn12_h5n1 | 10% | 6/6 | 6/6 |
| ny04_h3n2 | vn12_h5n1 | 5% | 6/6 | 6/6 |
| ny04_h3n2 | vn12_h5n1 | 2% | 5/6 | 5/6 |
| ny04_h3n2 | vn12_h5n1 | 1% | 1/6 | 0/6 |
| vn12_h5n1 | ny04_h3n2 | 50% | 6/6 | 6/6 |
| vn12_h5n1 | ny04_h3n2 | 10% | 6/6 | 6/6 |
| vn12_h5n1 | ny04_h3n2 | 5% | 6/6 | 6/6 |
| vn12_h5n1 | ny04_h3n2 | 2% | 4/6 | 4/6 |
| vn12_h5n1 | ny04_h3n2 | 1% | 4/6 | 2/6 |
| vn12_h5n1 | km17_h7n9 | 50% | 6/6 | 6/6 |
| vn12_h5n1 | km17_h7n9 | 10% | 6/6 | 6/6 |
| vn12_h5n1 | km17_h7n9 | 5% | 6/6 | 6/6 |
| vn12_h5n1 | km17_h7n9 | 2% | 6/6 | 6/6 |
| vn12_h5n1 | km17_h7n9 | 1% | 3/6 | 2/6 |
| km17_h7n9 | vn13_h5n1 | 50% | 6/6 | 6/6 |
| km17_h7n9 | vn13_h5n1 | 10% | 6/6 | 6/6 |
| km17_h7n9 | vn13_h5n1 | 5% | 6/6 | 6/6 |
| km17_h7n9 | vn13_h5n1 | 2% | 5/6 | 6/6 |
| km17_h7n9 | vn13_h5n1 | 1% | 3/6 | 1/6 |
| ah15_h9n2 | vn12_h5n1 | 50% | 6/6 | 6/6 |
| ah15_h9n2 | vn12_h5n1 | 10% | 6/6 | 6/6 |
| ah15_h9n2 | vn12_h5n1 | 5% | 6/6 | 6/6 |
| ah15_h9n2 | vn12_h5n1 | 2% | 4/6 | 3/6 |
| ah15_h9n2 | vn12_h5n1 | 1% | 1/6 | 1/6 |
| km17_h7n9 | ah15_h9n2 | 50% | 6/6 | 6/6 |
| km17_h7n9 | ah15_h9n2 | 10% | 6/6 | 6/6 |
| km17_h7n9 | ah15_h9n2 | 5% | 6/6 | 6/6 |
| km17_h7n9 | ah15_h9n2 | 2% | 6/6 | 5/6 |
| km17_h7n9 | ah15_h9n2 | 1% | 3/6 | 2/6 |
| pr8_h1n1 | ny04_h3n2 | 50% | 6/6 | 6/6 |
| pr8_h1n1 | ny04_h3n2 | 10% | 6/6 | 6/6 |
| pr8_h1n1 | ny04_h3n2 | 5% | 6/6 | 6/6 |
| pr8_h1n1 | ny04_h3n2 | 2% | 6/6 | 6/6 |
| pr8_h1n1 | ny04_h3n2 | 1% | 2/6 | 4/6 |
| cl14_h1n2 | mx12_h3n2 | 50% | 6/6 | - |
| cl14_h1n2 | mx12_h3n2 | 10% | 6/6 | - |
| cl14_h1n2 | mx12_h3n2 | 5% | 6/6 | - |
| cl14_h1n2 | mx12_h3n2 | 2% | 4/6 | - |
| cl14_h1n2 | mx12_h3n2 | 1% | 1/6 | - |

### The earlier statistic, per reference, with the present set

The 2026-11-21 entry below measured a different statistic on a
different set: the excess of reads agreeing on a *reference* other
than the leading one, in each of the eight segments, with 40
references, one per subtype. Rerun with the 136-record set (the
`single` and `lowest` tables of `mixed_samples_tables.py`, 3200 reads),
it no longer separates the cases: the highest excess in the samples of
one strain rises to 4.3 reads in the HA (0.9 before) and 11.1 in NS,
because the four references of a subtype share the reads of one virus,
and with that as the threshold the HA detects a mix only at 50% in two
pairs and at 5% in one, where it reached 1-2% in every pair before.

The statistic flucut reports counts the references of a subtype
together, which is why it does better than either: 5% in every run
against 1-2% for the per-reference statistic with the old set, and
nothing with the new one.

### Sequenced samples

flucut commit e872d2b on the first file of each of the 104 samples of
`dip_consensus/results/samples.tsv` (37 Nanopore runs, 102 isolates
H5N1 and 2 H5N8), and on every barcode of two of those runs. A first
file holds 450 to 14,000 reads, which gave 6 to 706 reads with several
voting probes in the HA (median 59) and 2 to 242 in the NA (median
56) - a quarter of what a simulated sample of 3200 reads gives, so
these samples are at the edge of what the statistic can see.

| set | samples | with at least one read of a second subtype | remarked |
|---|---|---|---|
| the 104 samples | 104 | 48 | 10 |
| two runs, every barcode | 48 | 21 | 4 |

- Of the samples not remarked, 0.36% of the HA reads counted and 0.50%
  of the NA reads were of a second subtype (0.74% and 0.67% in the two
  whole runs): the background the 3-read threshold lies above.
- The second subtypes seen are mostly those of other samples of the
  same run. In run 20250703_Influenza_Run_24_R10 (10 samples whose HA
  leads H5, 11 H9, 2 H3) the second subtypes are H9 (15 reads over the
  run), H5 (3), H3 (1), N2 (6) and N1 (4); in
  20240903_Influenza_Run_30_R10 (6 H5, 10 H9, 5 H6, 1 H3) they are H5
  (7), H4 (6), H10 (3), H9 (1), H6 (1), H3 (1), N2 (6) and N6 (5).
  Samples of one run showing each other's subtypes is what barcode
  crosstalk gives; H4 and H10 belong to no sample of their run, and
  are the subtypes whose references lie nearest the H5 of those
  samples. Which of crosstalk, contamination and a true mixture made
  any one of these reads is not decided here.
- Two H5N8 samples of 20220629_Influenza_Run_39 are remarked for the
  NA (7 reads of N2 of 154, 5 of N7 of 82) with only 34 and 12 reads
  on N8 itself: their NA lies far from every reference, so the probes
  of one read reach different subtypes. A remark on a gene whose
  leading subtype holds a small share of the reads says more about the
  references than about the sample.
- Two samples had a gene with no read counted at all (the NA of
  20250617_Influenza_Run_18_R10/barcode37, which has little influenza
  in its first file, and the HA of 20250709_Influenza_Run_26_R10/
  barcode01): the report then shows that gene as not counted.

### Not measured

Sequenced mixtures of known composition; mixes of three strains;
counting over all the reads of a sample rather than the first 2000;
short reads, whose probes overlap.

## 2026-11-27: the tools and the public runs, measured with one build

Everything below was run on 2026-11-27 with one build of flucut
(commit d26b9b1, `make`, gcc 13.3.0), and every output was kept, in
`/home/baia/prj/flucut/trimmer_benchmark_runs` (outside the repository;
its `README.md` lists the programs, its three run scripts every
command, `tables/` the result tables as TSV). The sections of
2026-10-30 and 2026-10-31 below were measured with successive builds
of those days, whose default was what `-r off --virus a` is now; where
a number of this entry replaces one of theirs, it says so.

**flucut is run in three configurations**, because its defaults
changed:

- *default*: the reads are classified against the built-in references
  (`flu-ab-references-v3-v1.fasta`, 168 records), the conserved termini
  are kept at the ends classified as terminal, and the whole primer is
  removed elsewhere; the primers of influenza A and B are both searched
  until the references show the type of the sample;
- `-r off`: no references, every primer base removed. The primers of
  influenza A and B are then searched in every read;
- `-r off --virus a`: the same with the primers of influenza A alone.
  This is what the sections of 2026-10-30 call the default.

Reads with several amplicons are written as several reads
(`--no-split` turns it off), so flucut can write more reads than it
reads; `score_reads.py` counts the reads split although they hold one
amplicon ("split wrongly") and, apart, the primer bases kept which
belong to a primer tail and those of the conserved terminus (kept on
purpose in the default configuration).

**Versions.** IRMA 1.4.0 (IRMA-core 0.11.0, IRMA-viz 0.2.2, LABEL
0.7.1), with its samtools 1.21 and minimap2 2.29; cutadapt 4.9; BBTools
39.81 (BBDuk); Porechop_ABI 0.5.1; Barbell 0.3.3 (bioconda; its
`annotate` takes the query files and the barcode types separated by
commas); Python 3.13.18 with edlib 1.3.9. The commands of every tool
are those of `run-tools.sh`. **dorado was not run**: it is not
installed on the machine and has no conda package; its numbers in the
sections of 2026-10-30 were not measured again.

The simulated reads are the same as on 2026-10-30 (same genome,
`simulate.py`, seed 1: the scores of the untrimmed reads are
identical). cutadapt, BBDuk, the IRMA-core trimmer, Porechop_ABI,
samtools ampliconclip and Barbell give exactly the reads-level scores
and the consensus of 2026-10-30, although cutadapt (5.2 then) and
BBTools (40.05 then) are other versions.

### Simulated reads without barcodes (`run-tools.sh`)

3200 reads; bases by their true origin (`tables/simulated_reads.tsv`):

| tool | written | lost | template removed | primer kept (tail + terminus) | flank kept | internal site kept | split wrongly |
|---|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102554 (29016 + 73538) | 127032 | 2698 | 0 |
| flucut, default | 3235 | 0 | 1175 | 70373 (121 + 70252) | 7733 | 23 | 60 |
| flucut `-r off` | 3173 | 0 | 855 | 2966 (255 + 2711) | 8057 | 83 | 0 |
| flucut `-r off --virus a` | 3173 | 0 | 680 | 1760 (85 + 1675) | 7472 | 23 | 0 |
| cutadapt | 3177 | 0 | 102408 | 3037 (223 + 2814) | 8784 | 25 | 0 |
| IRMA-core, window 40 | 3195 | 0 | 77 | 43474 (9578 + 33896) | 75068 | 1105 | 0 |
| IRMA-core, window 70 | 3200 | 0 | 130 | 13152 (889 + 12263) | 22890 | 660 | 0 |
| IRMA-core, window 120 | 3200 | 0 | 545 | 13133 (885 + 12248) | 22914 | 660 | 0 |
| BBDuk, hdist 1 | 3194 | 0 | 261 | 12974 (850 + 12124) | 22826 | 660 | 0 |
| BBDuk, hdist 2 | 3194 | 0 | 2977 | 7814 (214 + 7600) | 15831 | 502 | 0 |
| Porechop_ABI | 3182 | 6 | 28349 | 46964 (12390 + 34574) | 62672 | 1389 | 0 |
| Porechop_ABI, tuned | 3179 | 6 | 81812 | 9107 (882 + 8225) | 14313 | 25 | 0 |
| samtools ampliconclip | 3173 | 0 | 142 | 30 (0 + 30) | 135 | 1549 | 0 |

IRMA FLU-minion, summed over the 8 segments, with the reference
elongation (`SKIP_E=0`) and without it; the codon of the I351K site in
the majority consensus of HA (`tables/simulated_consensus.tsv`; I351K:
residue 6 of HA2, at the start of the fusion peptide, 351 counted on
the HA0 precursor from the initiator methionine):

| tool | missing 5' | missing 3' | beyond the ends or errors | ambiguous | codon | without elongation: missing 5', 3', errors, codon |
|---|---|---|---|---|---|---|
| untrimmed | 0 | 0 | 358 | 3 | AAA | 219, 276, 0, AAA |
| flucut, default | 0 | 0 | 2 | 8 | ATA | 219, 276, 0, ATA |
| flucut `-r off` | 96 | 103 | 0 | 0 | ATA | 219, 276, 0, ATA |
| flucut `-r off --virus a` | 96 | 103 | 0 | 0 | ATA | 219, 276, 0, ATA |
| cutadapt | 96 | 103 | 0 | 0 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 40 | 0 | 0 | 365 | 1 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 70 | 84 | 101 | 11 | 0 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 120 | 84 | 101 | 11 | 0 | ATA | 219, 276, 0, ATA |
| BBDuk, hdist 1 | 84 | 101 | 19 | 0 | ATA | 219, 276, 0, ATA |
| BBDuk, hdist 2 | 96 | 101 | 0 | 0 | ATA | 219, 276, 0, ATA |
| Porechop_ABI | 14 | 59 | 228 | 1 | ATA | 219, 276, 0, ATA |
| Porechop_ABI, tuned | 96 | 103 | 0 | 0 | ATA | 219, 276, 0, ATA |
| samtools ampliconclip | 96 | 103 | 0 | 0 | ATA | 219, 276, 0, ATA |

- **The consensus.** Every trimming tool gives ATA; the untrimmed reads
  give AAA. With `-r off`, flucut gives the consensus of 2026-10-30:
  12 and 13 bases missing at the ends of each segment (96 and 103 in
  all; 103 as an N appended by IRMA to segment 3 matches any base), no
  error. With its default options the ends are complete; the bases
  there are those of the primers: one ambiguous base per segment (the
  degenerate position of Uni12), one substitution in segment 2 (the 3'
  terminus of PR8 differs from the primer in one base) and one
  insertion in segment 3 (`tables/irma_checks_consensus_by_segment.tsv`).
  No other tool gives complete ends.
- **The reads, `-r off --virus a`.** 680 template bases removed, 1760
  primer bases, 7472 flank bases and 23 bases of the internal site
  kept: 680, 1819, 7542 and 23 on 2026-10-30.
- **The reads, `-r off`.** 855, 2966, 8057 and 83: worse on every
  column, because the primers of influenza B are searched as well and
  are sometimes taken for the primer of a read end.
- **The reads, default.** 121 bases of primer tails are kept (255 and
  85 with `-r off` and `-r off --virus a`), and the 70252 terminus
  bases are kept on purpose. 1175 template bases are removed, more than
  without references, and 65 reads of one amplicon are split (60 of
  them written in two pieces): all are complete amplicons of PA (30),
  PB2 (14), NP (13), PB1 (5) and NS (3), segments whose built-in reference is far from PR8; a
  primer-like sequence inside the read is taken for the start of a
  second amplicon. With the simulated genome as references
  (`-r genome.fasta`) no read is split wrongly and 428 template bases
  are removed.

### Simulated reads with barcodes

3200 reads simulated with `--barcodes 4`; the flank column counts the
adapter, barcode and random remnant bases:

| tool | written | lost | template removed | primer kept (tail + terminus) | flank kept | internal site kept | split wrongly |
|---|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102899 (29172 + 73727) | 423867 | 2731 | 0 |
| flucut, default | 3240 | 0 | 913 | 69706 (84 + 69622) | 802 | 44 | 64 |
| flucut `-r off` | 3174 | 0 | 317 | 1954 (176 + 1778) | 4939 | 64 | 0 |
| flucut `-r off --virus a` | 3174 | 0 | 268 | 956 (77 + 879) | 695 | 44 | 0 |
| cutadapt | 3184 | 0 | 107913 | 3371 (164 + 3207) | 29700 | 35 | 0 |
| IRMA-core, window 40 | 3200 | 0 | 0 | 102899 (29172 + 73727) | 423785 | 2731 | 0 |
| IRMA-core, window 70 | 3199 | 0 | 23 | 80547 (21429 + 59118) | 343053 | 2027 | 0 |
| IRMA-core, window 120 | 3200 | 0 | 121 | 13678 (973 + 12705) | 78267 | 705 | 0 |
| BBDuk, hdist 1 | 3200 | 0 | 97 | 17217 (1468 + 15749) | 82495 | 717 | 0 |
| BBDuk, hdist 2 | 3200 | 0 | 360 | 12193 (674 + 11519) | 59862 | 557 | 0 |
| Porechop_ABI | 3186 | 7 | 18100 | 48424 (12611 + 35813) | 212979 | 1298 | 0 |
| Porechop_ABI, tuned | 3179 | 7 | 30614 | 15361 (1628 + 13733) | 73752 | 693 | 0 |
| samtools ampliconclip | 3174 | 0 | 159 | 40 (0 + 40) | 88 | 1337 | 0 |
| Barbell | 3174 | 1 | 1883 | 445 (5 + 440) | 4375 | 21 | 0 |

| tool | missing 5' | missing 3' | beyond the ends or errors | ambiguous | codon | without elongation: missing 5', 3', errors, codon |
|---|---|---|---|---|---|---|
| untrimmed | 0 | 0 | 940 | 2 | ATA | 219, 276, 0, ATA |
| flucut, default | 4 | 0 | 1 | 7 | ATA | 219, 276, 0, ATA |
| flucut `-r off` | 96 | 104 | 0 | 0 | ATA | 219, 276, 0, ATA |
| flucut `-r off --virus a` | 96 | 104 | 0 | 0 | ATA | 219, 276, 0, ATA |
| cutadapt | 96 | 104 | 0 | 0 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 40 | 0 | 0 | 932 | 2 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 70 | 4 | 0 | 940 | 1 | ATA | 219, 276, 0, ATA |
| IRMA-core, window 120 | 72 | 103 | 66 | 0 | ATA | 219, 276, 0, ATA |
| BBDuk, hdist 1 | 72 | 58 | 95 | 0 | ATA | 219, 276, 0, ATA |
| BBDuk, hdist 2 | 94 | 79 | 0 | 0 | ATA | 219, 276, 0, ATA |
| Porechop_ABI | 14 | 60 | 646 | 1 | ATA | 219, 276, 0, ATA |
| Porechop_ABI, tuned | 46 | 103 | 229 | 1 | ATA | 219, 276, 0, ATA |
| samtools ampliconclip | 96 | 104 | 0 | 0 | ATA | 219, 276, 0, ATA |
| Barbell | 96 | 104 | 0 | 0 | ATA | 219, 276, 0, ATA |

flucut with `-r off --virus a`: 268, 956, 695 and 44 (267, 1019, 698
and 44 on 2026-10-30); the consensus is the same (96 and 104 missing,
no error). With the default options the consensus lacks 4 bases at one
5' end and has 1 error and 7 ambiguous bases, from the termini kept;
64 reads are split wrongly. Among the tools that search sequences, Barbell
leaves the fewest primer bases (445) and removes 7 times more template
than flucut `-r off --virus a`. The untrimmed reads give ATA
on this set, as on 2026-10-30.

The adapter search and the references, flucut alone
(`run-flucut-options.sh`, `tables/flucut_options.tsv`):

| flucut | written | template removed | tail kept | terminus kept | flank kept | internal site kept | split wrongly | not split |
|---|---|---|---|---|---|---|---|---|
| default | 3240 | 913 | 84 | 69622 | 802 | 44 | 64 | 0 |
| `-r off` | 3174 | 317 | 176 | 1778 | 4939 | 64 | 0 | 0 |
| `-r off --virus a` | 3174 | 268 | 77 | 879 | 695 | 44 | 0 | 0 |
| `-r` the genome | 3174 | 115 | 85 | 72528 | 802 | 44 | 0 | 0 |
| default `--adapters none` | 3243 | 935 | 105 | 69632 | 28246 | 99 | 64 | 0 |
| `-r off` `--adapters none` | 3176 | 329 | 197 | 2900 | 31194 | 111 | 0 | 0 |
| `-r off --virus a` `--adapters none` | 3177 | 287 | 98 | 2052 | 28189 | 99 | 0 | 0 |
| `-r` the genome `--adapters none` | 3177 | 137 | 106 | 72529 | 28246 | 99 | 0 | 0 |

### Reads with joined amplicons

3200 reads simulated with `--joined-share 0.05`: 173 hold two
amplicons.

| flucut | written | template removed | tail kept | terminus kept | flank kept | internal site kept | split wrongly | not split |
|---|---|---|---|---|---|---|---|---|
| default | 3411 | 1597 | 200 | 73858 | 8745 | 28 | 69 | 5 |
| `-r off` | 3310 | 1273 | 515 | 3585 | 9289 | 57 | 0 | 37 |
| `-r off --virus a` | 3310 | 946 | 357 | 2412 | 8580 | 28 | 0 | 37 |
| `-r` the genome | 3343 | 673 | 177 | 76045 | 8719 | 28 | 0 | 4 |

Without references 37 of the 173 are written in one piece; with the
genome as references 4, and none of the other reads is split. With the
built-in references 5 are not split and 69 reads are split wrongly.

### IRMA checks (`run-irma-checks.sh`)

Runs: `raw`, `flucut` (default), `notags`, `off` (`-r off`), `genome`
(`-r` the simulated genome). The codon is AAA for `raw` and ATA for the
others, with and without the elongation. `flucut` and `notags` give the
same IRMA read counts and the same consensus. With the elongation:
`off` lacks 12 and 13 bases per segment (12 at the 3' end of segment 3)
and has no error; `flucut` and `genome` have complete ends, 1 ambiguous
base per segment, 1 substitution in segment 2 and 1 base inserted or
beyond the end in segment 3; `raw` extends 13 to 32 bases beyond the 3'
ends with 0 to 28 insertions per segment. Without the elongation every
run lacks 20-45 and 20-58 bases.

### Low coverage (`run-coverage.sh`)

Differences of the majority consensus from the truth, summed over the
8 segments, and the codon (`tables/low_coverage.tsv`):

| reads per segment | seed | untrimmed | flucut, default | flucut `-r off` | cutadapt | IRMA-core w70 |
|---|---|---|---|---|---|---|
| 10 | 1 | 4, **AAA** | 2, ATA | 2, ATA | 2, ATA | 2, ATA |
| 10 | 2 | 36, **AAA** | 34, ATA | 34, ATA | 34, ATA | 34, ATA |
| 10 | 3 | 0, ATA | 0, ATA | 0, ATA | 2, ATA | 0, ATA |
| 20 | 1 | 0, ATA | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 20 | 2 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 20 | 3 | 1, ATA | 1, ATA | 1, ATA | 1, ATA | 1, ATA |
| 40 | 1 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 40 | 2 | 0, ATA | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 40 | 3 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA | 0, ATA |

The same as on 2026-10-30; flucut gives the same result with and
without references. All runs assembled 8 segments.

### The error rate of the reads and `-e auto`

Reads simulated at mean error rates of 1 to 12%
(`run-flucut-options.sh`). `-e auto` measured 1.0, 1.7, 3.0, 5.1 and
6.3% in the primer alignments of the first 1000 reads and chose 0.2 up
to 4% and 0.3 at 8 and 12%, as on 2026-10-30:

| mean error rate | flucut | `-e` chosen | written | template removed | tail kept | terminus kept | flank kept | internal site kept | split wrongly |
|---|---|---|---|---|---|---|---|---|---|
| 0.01 | default | 0.2 (1.0% measured) | 3171 | 550 | 14 | 72861 | 6627 | 1 | 0 |
| 0.01 | `-r off` | 0.2 (1.0% measured) | 3171 | 754 | 126 | 2032 | 6947 | 63 | 0 |
| 0.01 | `-r off --virus a` | 0.2 (0.9% measured) | 3171 | 607 | 10 | 1035 | 6374 | 1 | 0 |
| 0.01 | `-r` the genome | 0.2 (1.0% measured) | 3171 | 550 | 14 | 72967 | 6629 | 1 | 0 |
| 0.02 | default | 0.2 (1.7% measured) | 3187 | 955 | 25 | 71902 | 7652 | 11 | 18 |
| 0.02 | `-r off` | 0.2 (1.7% measured) | 3169 | 1005 | 195 | 2442 | 8212 | 136 | 0 |
| 0.02 | `-r off --virus a` | 0.2 (1.7% measured) | 3169 | 847 | 21 | 1386 | 7388 | 11 | 0 |
| 0.02 | `-r` the genome | 0.2 (1.7% measured) | 3169 | 738 | 25 | 72381 | 7653 | 11 | 0 |
| 0.04 | default | 0.2 (3.0% measured) | 3235 | 1175 | 121 | 70252 | 7733 | 23 | 60 |
| 0.04 | `-r off` | 0.2 (3.0% measured) | 3173 | 855 | 255 | 2711 | 8057 | 83 | 0 |
| 0.04 | `-r off --virus a` | 0.2 (3.0% measured) | 3173 | 680 | 85 | 1675 | 7472 | 23 | 0 |
| 0.04 | `-r` the genome | 0.2 (3.0% measured) | 3173 | 428 | 104 | 72403 | 7735 | 23 | 0 |
| 0.08 | default | 0.3 (5.1% measured) | 3321 | 7891 | 199 | 62838 | 5465 | 54 | 153 |
| 0.08 | `-r off` | 0.3 (5.1% measured) | 3164 | 6678 | 1384 | 12223 | 13246 | 704 | 0 |
| 0.08 | `-r off --virus a` | 0.3 (5.0% measured) | 3164 | 4448 | 148 | 1368 | 4929 | 54 | 0 |
| 0.08 | `-r` the genome | 0.3 (5.1% measured) | 3166 | 3822 | 181 | 69637 | 5506 | 54 | 2 |
| 0.12 | default | 0.3 (6.3% measured) | 3350 | 10589 | 492 | 51231 | 6953 | 101 | 183 |
| 0.12 | `-r off` | 0.3 (6.3% measured) | 3162 | 9206 | 2181 | 13554 | 13867 | 737 | 0 |
| 0.12 | `-r off --virus a` | 0.3 (6.3% measured) | 3161 | 6559 | 460 | 2729 | 6572 | 101 | 0 |
| 0.12 | `-r` the genome | 0.3 (6.3% measured) | 3180 | 6263 | 521 | 63688 | 7061 | 101 | 19 |

With `-r off --virus a` the scores at 1, 2 and 4% are those of
2026-10-30 within 90 bases; at 8 and 12% more template is removed than
then (4448 and 6559 against 3847 and 5916) and fewer primer and flank
bases are left (1516 and 3189 primer bases against 1691 and 3715). With
the default options the reads split wrongly grow with the error rate (0,
18, 60, 153, 183), and from 8% on some are split wrongly even with the
true genome as references (2 and 19).

With `-e` set by hand (template removed, primer kept, flank kept,
internal site kept):

| mean error rate | -e | `-r off --virus a` | `-r off` |
|---|---|---|---|
| 0.01 | 0.1 | 56, 2443, 8937, 85 | 56, 2738, 9062, 109 |
| 0.01 | 0.15 | 57, 1776, 8162, 85 | 62, 2109, 8292, 109 |
| 0.01 | 0.2 | 607, 1045, 6374, 1 | 754, 2158, 6947, 63 |
| 0.01 | 0.25 | 2155, 437, 3701, 1 | 3122, 5649, 7743, 263 |
| 0.01 | 0.3 | 2444, 382, 3219, 1 | 4407, 11202, 10686, 630 |
| 0.01 | 0.35 | 6141, 130, 866, 13 | 7198, 13393, 11032, 739 |
| 0.02 | 0.1 | 165, 3970, 11589, 114 | 164, 4409, 12038, 188 |
| 0.02 | 0.15 | 172, 2621, 9975, 114 | 184, 3138, 10508, 188 |
| 0.02 | 0.2 | 847, 1407, 7388, 11 | 1005, 2637, 8212, 136 |
| 0.02 | 0.25 | 3052, 568, 4038, 5 | 4362, 5676, 7887, 227 |
| 0.02 | 0.3 | 3374, 574, 3626, 5 | 5401, 11495, 11500, 764 |
| 0.02 | 0.35 | 7830, 234, 1004, 5 | 7693, 14071, 11686, 719 |
| 0.04 | 0.1 | 196, 9204, 16832, 227 | 196, 9451, 16943, 254 |
| 0.04 | 0.15 | 224, 5154, 13233, 227 | 230, 5424, 13342, 254 |
| 0.04 | 0.2 | 680, 1760, 7472, 23 | 855, 2966, 8057, 83 |
| 0.04 | 0.25 | 2814, 756, 4498, 3 | 3722, 6389, 8500, 181 |
| 0.04 | 0.3 | 3176, 763, 4184, 3 | 5396, 12224, 12154, 533 |
| 0.04 | 0.35 | 8227, 351, 1261, 3 | 9045, 15979, 12270, 634 |
| 0.08 | 0.1 | 440, 26073, 36528, 548 | 438, 26302, 36542, 548 |
| 0.08 | 0.15 | 533, 16612, 27732, 548 | 563, 16828, 27738, 548 |
| 0.08 | 0.2 | 1298, 6341, 13675, 146 | 1763, 7503, 13946, 174 |
| 0.08 | 0.25 | 4166, 1876, 5752, 64 | 5045, 7540, 9889, 273 |
| 0.08 | 0.3 | 4448, 1516, 4929, 54 | 6678, 13607, 13246, 704 |
| 0.08 | 0.35 | 8347, 918, 1948, 54 | 9375, 19454, 14231, 600 |
| 0.12 | 0.1 | 683, 42957, 55175, 1063 | 685, 43081, 55138, 1077 |
| 0.12 | 0.15 | 716, 30131, 43701, 1063 | 741, 30275, 43707, 1077 |
| 0.12 | 0.2 | 2382, 14155, 22600, 386 | 3136, 14934, 22437, 444 |
| 0.12 | 0.25 | 6489, 4907, 8716, 109 | 7036, 9909, 12096, 425 |
| 0.12 | 0.3 | 6559, 3189, 6572, 101 | 9206, 15735, 13867, 737 |
| 0.12 | 0.35 | 13315, 1916, 1857, 70 | 12054, 22363, 15537, 794 |

With the primers of influenza B searched (`-r off`), allowing more
errors leaves more primer bases, not fewer, from 0.25 on: at 4% errors
and `-e 0.3`, 12224 primer bases against 763 with `--virus a`. `-e
auto` chooses 0.3 for reads at 8% and more, so `-r off` without
`--virus a` is a poor configuration for such reads (13607 primer bases
left at 8%, against 1516).

### Time and memory, 32,000 reads (`run-speed.sh`)

The 3200 reads 10 times, three runs of every tool, the median. Machine:
2 x Intel Xeon Gold 6154, 64 cores, shared; the tools were confined to
4 processors (`MEASURE_CPUS=2-5`) while jobs of other users kept about
20 of the other cores busy (`timings/machine.txt`). The times of
2026-10-30 were measured on another machine, so only the order of the
tools can be compared across the two dates.

| tool | wall s | CPU s | peak MB | wall s, the three runs |
|---|---|---|---|---|
| flucut, default, 1 thread | 9.18 | 9.11 | 76 | 9.18, 9.27, 9.01 |
| flucut, default, 4 threads | 4.41 | 9.28 | 101 | 5.00, 4.41, 4.29 |
| flucut `-r off`, 1 thread | 18.59 | 18.57 | 27 | 18.74, 18.57, 18.59 |
| flucut `-r off`, 4 threads | 5.77 | 18.89 | 63 | 5.77, 5.49, 5.80 |
| flucut `-r off --virus a`, 1 thread | 3.88 | 3.85 | 22 | 3.91, 3.86, 3.88 |
| flucut `-r off --virus a`, 4 threads | 1.28 | 3.98 | 60 | 1.30, 1.28, 1.26 |
| flucut `-r` the genome (8 references), 4 threads | 1.75 | 4.94 | 88 | 1.81, 1.75, 1.73 |
| cutadapt, 4 cores | 4.10 | 13.85 | 48 | 4.10, 4.17, 3.81 |
| IRMA-core trimmer (1 thread) | 6.32 | 6.47 | 12 | 6.39, 6.32, 6.29 |
| BBDuk hdist 2, 4 threads (two passes) | 2.79 | 7.74 | 439 | 2.94, 2.76, 2.79 |
| Porechop_ABI tuned, 4 threads | 25.72 | 64.99 | 254 | 25.96, 25.72, 25.70 |
| minimap2 + samtools ampliconclip, 4 threads | 12.13 | 22.32 | 124 | 12.24, 12.03, 12.13 |

Barcoded reads:

| tool | wall s | CPU s | peak MB | wall s, the three runs |
|---|---|---|---|---|
| flucut, default, 1 thread | 9.38 | 9.36 | 81 | 9.46, 9.38, 9.35 |
| flucut, default, 4 threads | 4.74 | 9.58 | 104 | 4.74, 5.12, 4.54 |
| flucut `-r off`, 1 thread | 19.90 | 19.88 | 27 | 19.90, 19.90, 19.91 |
| flucut `-r off`, 4 threads | 5.98 | 20.04 | 65 | 5.98, 6.00, 5.68 |
| flucut `-r off --virus a`, 1 thread | 4.09 | 4.07 | 28 | 4.10, 4.09, 4.08 |
| flucut `-r off --virus a`, 4 threads | 1.34 | 4.25 | 63 | 1.45, 1.33, 1.34 |
| flucut `-r` the genome (8 references), 4 threads | 1.82 | 5.22 | 91 | 1.85, 1.82, 1.81 |
| cutadapt, 4 cores | 4.23 | 14.30 | 44 | 4.69, 4.23, 4.09 |
| IRMA-core trimmer (1 thread) | 7.18 | 7.35 | 12 | 7.18, 7.18, 7.22 |
| BBDuk hdist 2, 4 threads (two passes) | 2.94 | 8.04 | 433 | 2.94, 3.22, 2.90 |
| Porechop_ABI tuned, 4 threads | 26.41 | 66.33 | 262 | 26.70, 26.41, 26.15 |
| minimap2 + samtools ampliconclip, 4 threads | 12.53 | 23.20 | 130 | 12.53, 12.52, 13.77 |
| Barbell, 4 threads (annotate, filter, trim) | 3.53 | 5.30 | 68 | 3.53, 3.71, 3.53 |

- With the primers of influenza A alone and no references, flucut is
  the fastest tool (1.28 s with 4 threads, 60 MB), as on 2026-10-30
  (1.62 s on that machine).
- With its default options it takes 4.4 s with 4 threads and 9.2 s
  with 1 (101 and 76 MB): slower than BBDuk (2.8 s) and about as fast
  as cutadapt (4.1 s). With the 8 segments of the genome as references
  it takes 1.75 s, so the time goes into classifying these reads
  against the 168 built-in references, not into the classification as
  such; on the public runs below the default is as fast as with 8
  references. What takes the time on the simulated reads was not
  examined.
- `-r off` takes 18.6 s with 1 thread and 5.8 s with 4, 4.5 to 4.8
  times the time with `--virus a`: the primers of influenza B are
  searched in every read.

### Time and memory at the scale of a run

The three Nanopore runs below, 6 times (1,129,506 reads, 982 million
bases), 4 threads on the same 4 processors, three runs, the median
(`tables/speed_run_scale.tsv`):

| flucut | wall s | CPU s | peak MB | reads per second |
|---|---|---|---|---|
| default | 38.2 | 149.9 | 55 | 29,600 |
| `-r off` | 114.7 | 456.7 | 32 | 9,800 |
| `-r` QB222556-QB222563 | 35.8 | 139.7 | 46 | 31,500 |

On 2026-10-31, 34.2 s, 127.2 CPU s and 45 MB with the same references
on another machine.

### Three public Nanopore runs (`run-real-nanopore.sh`)

SRR36760543, SRR36760506 and SRR36760520 (BioProject PRJNA1400594;
47,990, 62,842 and 77,419 reads, downloaded from ENA on 2026-11-27),
each with the eight GenBank segments of its isolate (PZ239631.1 to
PZ239638.1, PZ239807.1 to PZ239814.1, PZ239711.1 to PZ239718.1; coding
sequences). `-e auto` measured 16% errors in the primer alignments of
each run and chose 0.3.

The 5' ends of the reads by origin, flucut with its default options
(H5N1 references chosen from the built-in set; internal share =
internal / (terminal + internal); `tables/public_read_origins.tsv`):

| run | reads | reads written | 5' terminal | 5' internal | not located | internal share | HA reads internally primed |
|---|---|---|---|---|---|---|---|
| SRR36760543 | 47,990 | 48,165 | 35,786 | 4,964 | 6,590 | 12.2% | 64.3% |
| SRR36760506 | 62,842 | 65,844 | 55,039 | 8,329 | 1,083 | 13.1% | 62.8% |
| SRR36760520 | 77,419 | 77,629 | 28,102 | 23,045 | 21,665 | 45.1% | 92.2% |

With the complete segments of one H5N1 isolate as references
(QB222556-QB222563, the references of 2026-10-31):

| run | reads | reads written | 5' terminal | 5' internal | not located | internal share | HA reads internally primed |
|---|---|---|---|---|---|---|---|
| SRR36760543 | 47,990 | 48,196 | 35,261 | 4,914 | 7,188 | 12.2% | 64.4% |
| SRR36760506 | 62,842 | 65,922 | 54,092 | 8,310 | 2,085 | 13.3% | 63.0% |
| SRR36760520 | 77,419 | 77,624 | 27,901 | 23,089 | 21,819 | 45.3% | 92.2% |

The shares of 2026-10-31 were 12.0, 12.9 and 45.8%. The share counts
the read ends of the whole run; in the HA alone, 63 to 92% of the reads
are internally primed. The largest sites are in the HA, at 1083-1118 of
the built-in reference PV571614.1 (1065-1102 of QB222559.1), in all
three runs (`tables/public_internal_sites.tsv`). The other segments are
not free of it: in SRR36760506, 28% of the PA reads and 20% of the PB1
reads; in SRR36760520, 93% of the PB1 reads and 39% of the PB2 reads.

With the segments of the isolate as references (coding sequences,
without the untranslated regions) the terminal ends are not located:

| run | reads | reads written | 5' terminal | 5' internal | not located | internal share | HA reads internally primed |
|---|---|---|---|---|---|---|---|
| SRR36760543 | 47,990 | 47,971 | 91 | 4,942 | 42,114 | 98.2% | 63.8% |
| SRR36760506 | 62,842 | 64,575 | 128 | 8,212 | 54,866 | 98.5% | 62.3% |
| SRR36760520 | 77,419 | 77,424 | 43 | 23,198 | 49,388 | 99.8% | 92.0% |

Each tool on each run: the reads over the codon of the site, mapped to
the HA of the isolate (`site_reads.py`: reads from amplicons started
upstream, which show the template codon, and reads which still carry
the primer codon), the IRMA FLU-minion consensus against that of the
untrimmed reads, and the time of the trimming (4 threads, the 4
processors above; `tables/public_site_reads.tsv`,
`public_consensus.tsv`, `public_bases.tsv`, `public_speed.tsv`).

SRR36760543:

| reads | written | bases kept | template reads (upstream, ATA) | primer codon left (at the site + other, AAA) | HA codon (IRMA) | differences from the untrimmed consensus | wall s | peak MB |
|---|---|---|---|---|---|---|---|---|
| untrimmed | 47,990 | 100.0% | 869 | 1745 (1720 + 25) | **AAA** | 0 |  |  |
| flucut, default | 48,165 | 97.7% | 870 | 0 (0 + 0) | ATA | 2 (HA 2) | 2.21 | 54 |
| flucut `-r off` | 47,948 | 94.9% | 869 | 36 (31 + 5) | ATA | 2 (HA 2) | 5.47 | 31 |
| flucut `-r` the isolate | 47,971 | 95.7% | 869 | 0 (0 + 0) | ATA | 2 (HA 2) | 4.10 | 44 |
| flucut `-r` QB222556-QB222563 | 48,196 | 97.7% | 870 | 0 (0 + 0) | ATA | 2 (HA 2) | 1.93 | 45 |
| cutadapt | 47,988 | 91.5% | 632 | 6 (5 + 1) | ATA | 2 (HA 2) | 3.49 | 42 |
| BBDuk | 47,973 | 96.2% | 865 | 147 (126 + 21) | ATA | 2 (HA 2) | 2.92 | 469 |
| IRMA-core | 47,990 | 96.4% | 869 | 190 (166 + 24) | ATA | 2 (HA 2) | 7.25 | 12 |

SRR36760506:

| reads | written | bases kept | template reads (upstream, ATA) | primer codon left (at the site + other, AAA) | HA codon (IRMA) | differences from the untrimmed consensus | wall s | peak MB |
|---|---|---|---|---|---|---|---|---|
| untrimmed | 62,842 | 100.0% | 1341 | 3009 (2938 + 71) | **AAA** | 0 |  |  |
| flucut, default | 65,844 | 97.9% | 1356 | 0 (0 + 0) | ATA | 3 (HA 2, PA 1) | 2.67 | 60 |
| flucut `-r off` | 64,484 | 95.1% | 1343 | 101 (94 + 7) | ATA | 3 (HA 2, PA 1) | 7.22 | 31 |
| flucut `-r` the isolate | 64,575 | 95.7% | 1342 | 0 (0 + 0) | ATA | 3 (HA 2, PA 1) | 5.78 | 43 |
| flucut `-r` QB222556-QB222563 | 65,922 | 97.9% | 1355 | 0 (0 + 0) | ATA | 3 (HA 2, PA 1) | 3.03 | 48 |
| cutadapt | 62,841 | 89.1% | 932 | 21 (17 + 4) | ATA | 3 (HA 2, PA 1) | 4.64 | 44 |
| BBDuk | 62,720 | 96.1% | 1334 | 243 (199 + 44) | ATA | 3 (HA 2, PA 1) | 3.31 | 460 |
| IRMA-core | 62,841 | 96.4% | 1341 | 304 (243 + 61) | ATA | 3 (HA 2, PA 1) | 9.12 | 12 |

SRR36760520:

| reads | written | bases kept | template reads (upstream, ATA) | primer codon left (at the site + other, AAA) | HA codon (IRMA) | differences from the untrimmed consensus | wall s | peak MB |
|---|---|---|---|---|---|---|---|---|
| untrimmed | 77,419 | 100.0% | 611 | 9208 (9019 + 189) | **AAA** | 0 |  |  |
| flucut, default | 77,629 | 96.1% | 611 | 0 (0 + 0) | ATA | 8 (HA 2, PB1 5, PB2 1) | 3.37 | 54 |
| flucut `-r off` | 77,294 | 93.3% | 610 | 274 (241 + 33) | ATA | 8 (HA 2, PB1 5, PB2 1) | 7.95 | 28 |
| flucut `-r` the isolate | 77,424 | 94.4% | 610 | 0 (0 + 0) | ATA | 8 (HA 2, PB1 5, PB2 1) | 5.38 | 44 |
| flucut `-r` QB222556-QB222563 | 77,624 | 96.0% | 611 | 1 (1 + 0) | ATA | 8 (HA 2, PB1 5, PB2 1) | 2.85 | 44 |
| cutadapt | 77,409 | 88.6% | 482 | 30 (26 + 4) | ATA | 8 (HA 2, PB1 5, PB2 1) | 5.08 | 49 |
| BBDuk | 77,310 | 95.3% | 610 | 787 (656 + 131) | ATA | 8 (HA 2, PB1 5, PB2 1) | 3.29 | 402 |
| IRMA-core | 77,417 | 95.9% | 611 | 1033 (860 + 173) | ATA | 8 (HA 2, PB1 5, PB2 1) | 9.32 | 12 |

- **The consensus.** In all three runs the untrimmed reads give AAA and
  every trimming tool ATA. The consensus of the untrimmed reads is
  identical to the GenBank record of the isolate in the four segments
  compared (PB2, PB1, PA, HA).
- **More than one base, and more than the HA.** Every tool changes the
  same bases, all at internal priming sites reported by flucut. In the
  HA two: the codon (K to I at residue 351) and the first base of the
  site, 5 bases before (silent). In SRR36760506 one base of the PA
  (residue 489 of the PA protein, S in the untrimmed consensus and in
  PZ239807.1, C after trimming and in the other two isolates), where
  748 reads start. In SRR36760520 five bases of the PB1 (residues 457,
  459 and 460) and one of the PB2 (residue 682), where 966 and 544
  reads start. These were found by comparing the consensus sequences;
  the reads at these sites were not counted by where they start, as
  was done for the HA codon.
- **The reads.** flucut with references leaves at most 1 read with the
  primer codon and keeps the template reads (at most 1 fewer). `-r
  off` leaves 31, 94 and 241 (`COMPARISON.md` gave 7 for the first
  run, from a run of which nothing was recorded here); cutadapt, not anchored, loses 21 to 31% of the template
  reads (it cuts them at the site) and 8 to 11% of all bases; BBDuk
  leaves 126 to 656 reads with the primer codon and the IRMA-core
  trimmer 166 to 860.
- **Reads written.** flucut writes more reads than it reads: 515, 3332
  and 546 reads were split.
- **Time.** flucut with its default options takes 2.2 to 3.4 s on these
  runs, less than cutadapt (3.5 to 5.1 s), BBDuk (2.9 to 3.3 s) and the
  IRMA-core trimmer (7.3 to 9.3 s); `-r off` takes 5.5 to 8.0 s.

### The public Illumina run SRR34913296 (`run-real-illumina.sh`)

282,828 pairs, flucut with `-p illumina`; references of the isolate:
PX279895.1 to PX279902.1. The site is at 1050-1061 of the HA coding
sequence PX279898.1 and the codon at 1054-1056: residue 352 in this
isolate, whose cleavage site is one residue longer.

| reads | written | bases kept | template reads (upstream, ATA) | primer codon left (at the site + other, AAA) | HA codon (IRMA) | differences from the untrimmed consensus | wall s | peak MB |
|---|---|---|---|---|---|---|---|---|
| untrimmed | 565,656 | 100.0% | 35 | 221 (92 + 129) | **AAA** | 0 |  |  |
| flucut, default | 566,100 | 99.4% | 34 | 0 (0 + 0) | ATA | 1 (HA 1) | 7.90 | 43 |
| flucut `-r off` | 565,733 | 98.9% | 35 | 0 (0 + 0) | ATA | 1 (HA 1) | 17.00 | 17 |
| flucut `-r` the isolate | 565,959 | 99.1% | 34 | 0 (0 + 0) | ATA | 1 (HA 1) | 5.29 | 31 |
| cutadapt | 565,513 | 97.8% | 25 | 8 (5 + 3) | ATA | 1 (HA 1) | 4.05 | 46 |
| cutadapt, anchored | 565,656 | 99.4% | 35 | 20 (9 + 11) | ATA | 1 (HA 1) | 2.26 | 45 |
| BBDuk | 565,656 | 99.3% | 35 | 21 (10 + 11) | ATA | 1 (HA 1) | 3.03 | 384 |
| IRMA-core | 565,656 | 99.4% | 35 | 72 (58 + 14) | ATA | 1 (HA 1) | 15.86 | 12 |

- IRMA FLU gives AAA from the untrimmed reads (as PX279898.1) and ATA
  from the reads of every tool; the codon is the only difference in the
  8 segments, as on 2026-10-30.
- flucut keeps 99.4% of the bases with its default options and 99.1%
  with the segments of the isolate as references (99.1% on
  2026-10-30). One of the 35 template reads is no longer counted
  upstream after flucut with references.
- cutadapt, not anchored, keeps 25 of the 35 template reads; anchored
  it keeps all and leaves 20 reads with the primer codon; BBDuk leaves
  21 and the IRMA-core trimmer 72.
- The two files of a pair are trimmed as two inputs, and reads are
  split in each (447 in all): the files written have 283,041 and
  283,059 reads. IRMA accepted them.
- The origin of the read ends is not meaningful for these reads
  (fragments: 88% have no primer), and the mean coverage of the HA was
  not computed again.

### Not measured again

dorado (see above), so its rows of 2026-10-30 and its comparison with
flucut on SRR36760543 stand as they were. The scan of the GenBank
records. Barbell with `--use-extended`. The other tools at other error
rates. The seven other Illumina runs of the scan.

## 2026-11-24: the subtype named, the references of each subtype and the votes

flucut names the subtype of a sample after the references it chooses
for the HA and the NA. Two panels of simulated reads measure how often
that name is right (`benchmark/reference_choice/README.md`, "naming the subtype of a
sample"), at the error rates 4, 8 and 12%:

- the 17 genomes of the reference-choice study (`reference_choice_
  genomes.tsv`): subtypes H1 to H3, H5, H7, H9 and H10 with six NA
  subtypes, hosts from poultry to horses, 1934 to 2017, every continent
  but Africa;
- 16 genomes which cover every HA subtype (H1 to H16) and every NA
  subtype (N1 to N9) (`subtype_panel_genomes.tsv`): the HA of one
  subtype and the NA of one subtype with the internal genes of
  A/Puerto Rico/8/1934, a combination put together for the measure.
  None of their HA and NA records is in the built-in set, and each was
  collected in another place, host or decade than the references of its
  subtype.

Three reference sets: one record per HA and NA subtype (61 records),
four per subtype (136 records, of different decades, hosts and places)
and the 31 references built from the 39 seed sequences of IRMA 1.4.0
(module FLU) by `scripts/irma_references.py`, which attaches to each
seed the untranslated regions of a record of the same segment and
subtype (the 8 seeds of influenza B are left out, as the primer scheme
is that of influenza A). The votes of the references of a subtype
are counted together before the reference is chosen within it
(`src/core/auto-settings.c`), which is what makes several references per
subtype work at all:

| references per subtype | records | votes counted | 17 genomes (51) | every subtype (48) | ends not located |
|---|---|---|---|---|---|
| one | 61 | per reference | 48 | 44 | 0.161 |
| one | 61 | per subtype | 48 | 45 | 0.157 |
| four | 136 | per reference | 48 | 44 | 0.156 |
| four | 136 | per subtype | **51** | **46** | **0.131** |
| from IRMA's seeds | 31 | per subtype | **51** | **48** | 0.148 |

Counting the votes per reference, four references of a subtype are
worse than one: in an H13 sample they shared 178 votes (95, 61, 15 and
7) while the single H16 reference led with 153, and 371 of the 899
located probes were dropped as ambiguous because several H13 references
matched them equally well. Counting them together, and not calling a
probe ambiguous when the references matching it equally are of one
segment and subtype, turns both around: the same sample gives 506 votes
for H13 against 248 for H16.

What the set of four per subtype fixes: the human H2N2 of 1957, named
H5 with one reference per subtype at all three error rates (H2 and H5
are sister clades, and the single H2 reference was a recent avian one),
and the H6 of a Chinese goose, named H5, H9 or H10. Two samples of the
panel of every subtype are still named wrongly, each at one error rate
only (H2 at 12%, H13 at 4%). The references chosen are also closer: the
read ends whose origin cannot be determined fall from 16.1% to 13.1%.

The reads are simulated with an internal priming site in the HA only,
so the internal priming reported for the other segments measures what
the references get wrong: it is 0.5% of their reads with every set.

**Time and memory.** Counting the votes per subtype costs nothing, and
neither does a larger set. Reads of a real Nanopore run, 8 threads,
three runs of each combination (`benchmark/reference_choice/time-reference-sets.sh`),
wall seconds and peak memory, with the vote counted per reference
("before") and per subtype ("after"):

| reads | references | before | after | peak MB |
|---|---|---|---|---|
| 183,380 | 61 | 3.57 | 3.51 | 70 |
| 183,380 | 136 | 3.46 | 3.42 | 73 |
| 183,380 | 31 (IRMA) | 3.29 | 3.22 | 70 |
| 3,000 | 61 | 0.41 | 0.41 | 42 |
| 3,000 | 136 | 0.45 | 0.45 | 44 |
| 3,000 | 31 (IRMA) | 0.35 | 0.35 | 42 |

The spread between the three runs of a combination is at most 0.08 s,
so the differences between before and after are at the edge of what the
measure resolves; where they are visible at all, the new rule is the
faster of the two, as it drops fewer probes as ambiguous and therefore
reaches a decision from the first 2000 reads more often.

The references are restricted to one per segment after the vote, so
only the vote and the k-mer index see the whole set: going from 61 to
136 records costs 3 MB of memory and no time at the scale of a full
run. What does grow is the download (74 KB for 40 records, 113 KB for
61, 248 KB for 136).

## 2026-11-21: the choice of the reference of each segment

(Measured with the votes counted per reference, before they were
counted per subtype; the tables of the constants and of the termini
below do not depend on that.)

Which reference flucut picks for a segment (`src/core/auto-settings.h`:
`AUTO_REFERENCE_CLOSE_SHARE`, `AUTO_REFERENCE_MIN_VOTES`,
`AUTO_REFERENCE_MIN_SHARE`), measured on simulated reads of 17 genomes
which are not in the built-in set (`benchmark/reference_choice/README.md`, "the choice
of the reference of each segment"), at the error rates 4, 8 and 12%:
51 samples of 3200 reads, 2040 scored classifications (each sample
against the references of each subtype and against the whole set), and
3672 segment decisions over samples of 30 to 3200 reads.

The measure is the share of the read ends with a primer whose origin
(terminal or internal) and position on the reference flucut gets right
(`benchmark/reference_choice/score_read_ends.py`, 5 bases of tolerance). The truth of
each base comes from the simulator; the true position is carried over
to each reference by a global alignment of the simulated segment with
it.

### Recommendation: keep AUTO_REFERENCE_CLOSE_SHARE at 0.5

In the zone it governs, the value makes no measurable difference. The
constant decides, in a segment without a clear lead, whether the
reference of the common subtype is taken instead of the leading one.
In the segments where that changes the reference, the accuracy of the
two references, by the ratio of their votes (percentage points, the
followed reference against the leading one):

| votes / votes of the leader | segments | mean difference | median | better by > 2 | worse by > 2 | worst |
|---|---|---|---|---|---|---|
| 0.00-0.25 | 181 | -7.2 | -2.0 | 14 | 93 | -64 |
| 0.25-0.50 | 163 | +10.4 | -0.3 | 48 | 56 | -51 |
| 0.50-0.75 | 196 | -1.4 | +0.0 | 56 | 66 | -79 |
| 0.75-1.00 | 161 | -0.2 | +0.3 | 51 | 35 | -89 |

Above a ratio of 0.25 the two are equally good: the median difference
is within 0.3 points of zero in every bin, and about as many segments
gain as lose more than 2 points. Below 0.25 the followed reference is
clearly the worse one (93 segments worse against 14 better), so the
constant does do something: it keeps a reference with few votes from
being followed. Any value from 0.25 to 1 does that; 0.5 lies in the
middle of the flat zone, and nothing in these runs argues for moving
it.

The same holds over all the segments of a run, where the value changes
little besides how many segments are labelled "follow":

close share:

| close share | clear | follow | leader | all kept | lost, not clear | lost, follow | lost, every segment | segments losing > 5 |
|---|---|---|---|---|---|---|---|---|
| never | 1526 | 567 | 1243 | 336 | 10.0 | 13.2 | 6.5 | 742 |
| 0.75 | 1526 | 1214 | 596 | 336 | 10.0 | 11.7 | 6.5 | 751 |
| 0.5 | 1526 | 1410 | 400 | 336 | 10.2 | 10.8 | 6.6 | 774 |
| 0.25 | 1526 | 1573 | 237 | 336 | 9.2 | 10.1 | 6.1 | 764 |
| 0.0 | 1526 | 1754 | 56 | 336 | 10.0 | 10.0 | 6.5 | 812 |

(lost: the mean accuracy lost against the best of the five references
of the segment, in percentage points; a segment whose reference is not
chosen keeps all of them, as flucut does.)

The real H5N1 sample which raised the question
(`20240814_Influenza_Run_26_R10_barcode04`) behaves as the
simulations: with 0.5 its NS takes the H5N1 reference (812 votes
against 1198 for H7N9) and its PB2 likewise (384 against 517). In the
simulations both references of such a segment classify the read ends
equally well, so neither choice is an improvement or a loss.

### The other two constants

Neither is critical either. Requiring fewer votes gives more segments a
reference and changes the mean loss by less than a point:

least votes:

| least votes | clear | follow | leader | all kept | lost, not clear | lost, follow | lost, every segment | segments losing > 5 |
|---|---|---|---|---|---|---|---|---|
| 5 | 1820 | 1325 | 506 | 21 | 9.6 | 10.6 | 6.0 | 735 |
| 10 | 1702 | 1379 | 480 | 111 | 9.8 | 10.6 | 6.3 | 757 |
| 20 | 1526 | 1410 | 400 | 336 | 10.2 | 10.8 | 6.6 | 774 |
| 40 | 1286 | 1291 | 358 | 737 | 10.4 | 10.9 | 6.6 | 775 |
| 80 | 1057 | 1186 | 284 | 1145 | 10.7 | 10.7 | 6.7 | 785 |

The leading reference of a segment with few votes is usually the one
which leads with all the reads, as soon as it has a clear share of
them: with 10 to 19 votes and a share above 60%, it was the one
leading with 3200 reads in 172 of 172 segments; with a share below
50%, in 116 of 181. The value in brackets is the mean accuracy lost by
taking that leader:

| votes of the leader | share 0-50% | share 50-60% | share 60-70% | share 70-80% | share 80-100% |
|---|---|---|---|---|---|
| 1-4 | 25 / 51 (15.3) | 27 / 42 (3.3) | 14 / 20 (7.2) | 6 / 6 (2.1) | 60 / 63 (7.0) |
| 5-9 | 74 / 123 (13.5) | 23 / 26 (4.2) | 18 / 22 (5.2) | 23 / 23 (4.9) | 71 / 73 (2.7) |
| 10-19 | 116 / 181 (11.7) | 57 / 68 (5.2) | 38 / 38 (5.7) | 33 / 33 (3.2) | 101 / 101 (2.5) |
| 20-39 | 123 / 174 (10.2) | 64 / 68 (9.7) | 47 / 47 (5.9) | 39 / 39 (2.1) | 150 / 150 (1.7) |
| 40-79 | 158 / 195 (6.6) | 66 / 67 (6.2) | 40 / 40 (3.7) | 39 / 39 (2.2) | 147 / 147 (1.7) |
| >= 80 | 346 / 384 (8.4) | 160 / 162 (8.6) | 166 / 166 (3.3) | 100 / 100 (0.7) | 590 / 590 (2.0) |

The share from which a lead is called clear is just as flat:

clear share:

| clear share | clear | follow | leader | all kept | lost, not clear | lost, follow | lost, every segment | segments losing > 5 |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 1867 | 1252 | 253 | 300 | 10.4 | 11.6 | 6.6 | 778 |
| 0.6 | 1526 | 1410 | 400 | 336 | 10.2 | 10.8 | 6.6 | 774 |
| 0.7 | 1227 | 1582 | 513 | 350 | 9.0 | 9.5 | 6.4 | 765 |
| 0.8 | 1022 | 1530 | 712 | 408 | 8.4 | 9.2 | 6.4 | 761 |
| 0.9 | 746 | 1550 | 888 | 488 | 7.7 | 8.7 | 6.3 | 753 |

### Restricting the references hardly changes the accuracy

Each segment against its chosen reference, compared with keeping all
five references of the segment:

| chosen | segments | mean difference to all the references | better by > 2 | worse by > 2 | worst |
|---|---|---|---|---|---|
| clear | 1526 | -0.0 | 2 | 4 | -9 |
| every segment | 3336 | -0.7 | 63 | 140 | -98 |
| follows | 1410 | -1.9 | 23 | 120 | -98 |
| leader | 400 | +1.2 | 38 | 16 | -83 |

Choosing is on average 0.7 points worse than keeping all of them: a
read end is mapped to whichever reference of its segment fits best,
and a position on another reference of the same segment is almost
always as good. The restriction is there for other reasons (the reads
of a sample are not scattered over five references in the report and
the coverage, and the internal priming is not split), and it costs
nothing worth measuring.

### What does cost accuracy: the termini of the references

Accuracy differs far more between references than between rules. The
built-in references are complete coding sequences, but several lack
bases of their UTRs. The bases missing at each end (start, end), with
the mean accuracy with that reference in brackets:

| segment | H1N1 | H3N2 | H5N1 | H7N9 | H9N2 |
|---|---|---|---|---|---|
| PB2 | 10, 13 (91) | 12, 13 (71) | 12, 13 (92) | 0, 0 (92) | 0, 0 (92) |
| PB1 | 10, 13 (89) | 12, 13 (90) | 18, 17 (14) | 0, 0 (93) | 2, 7 (92) |
| PA | 12, 12 (91) | 12, 12 (76) | 14, 15 (76) | 0, 0 (90) | 7, 2 (91) |
| HA | 10, 13 (2) | 31, 9 (23) | 9, 11 (17) | 0, 0 (12) | 0, 19 (2) |
| NP | 10, 13 (78) | 12, 11 (52) | 12, 13 (86) | 0, 0 (87) | 6, 2 (84) |
| NA | 10, 10 (35) | 11, 18 (42) | 10, 13 (35) | 0, 0 (12) | 0, 0 (47) |
| M | 17, 0 (69) | 12, 13 (79) | 12, 14 (87) | 0, 0 (92) | 0, 0 (89) |
| NS | 12, 1 (84) | 0, 0 (88) | 12, 13 (89) | 0, 0 (84) | 0, 0 (75) |

A reference which lacks more than the primer at an end (12 bases at
the 5' end, 13 at the 3') cannot tell a terminal read end from an
internal one there: the start of the segment in the reads lies inside
the reference, so flucut reports the origin as unknown. The H5N1 PB1
reference (18 and 17 bases missing) gets 14% of its read ends right
where the other references of that segment get 89 to 93%. Cutting a
complete reference shows it directly: with 12 and 13 bases removed the
accuracy of PB1 does not change (729 of 742 ends), with 18 and 13 it
halves (386), with 24 at each end no end is classified at all.

The internal genes (not HA and NA):

| bases lacking at an end | references x samples | mean accuracy |
|---|---|---|
| 0-0 | 510 | 88 |
| 1-12 | 357 | 81 |
| > 12 | 663 | 78 |

This is a property of the reference set, not of the choice: which
reference of a segment is picked matters less than whether the
references reach their termini. Replacing the accessions which lack
their UTRs (`src/seq/references/builtin-references.c`) would gain more than any value
of the three constants.

### Mixed infections: HA and NA, down to 1-2%

A segment whose votes are split has two causes which the votes alone
do not separate: one strain lying between two references (the probes
of the same read vote for different references), or two strains in the
sample (the probes of a read agree, the reads disagree with each
other). `src/analysis/read-agreement.h` counts, per segment, the reads with
several voting probes which all vote for one reference, and the number
expected if each probe voted independently of its read. It is reported
in the `-v` log only and changes no reference.

The statistic of a segment is the excess of reads agreeing on a
reference other than the leading one. In 102 samples of one strain
(the 17 genomes at three error rates and two seeds) it stays small;
its highest value per segment is the threshold used below:

| segment | samples | reads with several voting probes (median) | most reads agreeing on another reference | highest excess |
|---|---|---|---|---|
| PB2 | 102 | 236 | 5 | 1.5 |
| PB1 | 102 | 230 | 14 | 6.7 |
| PA | 102 | 232 | 11 | 5.7 |
| HA | 102 | 204 | 1 | 0.9 |
| NP | 102 | 230 | 6 | 3.0 |
| NA | 102 | 182 | 15 | 2.3 |
| M | 102 | 239 | 18 | 8.2 |
| NS | 102 | 232 | 23 | 12.9 |

In mixes of two strains (the minor one at 50, 10, 5, 2 and 1% of the
reads, 6 runs each), the lowest minor fraction above the threshold in
every run, by segment:

| major | minor | PB2 | PB1 | PA | HA | NP | NA | M | NS |
|---|---|---|---|---|---|---|---|---|---|
| ny04_h3n2 | vn12_h5n1 | 50% | - | - | 1% | - | 50% | - | - |
| vn12_h5n1 | ny04_h3n2 | - | - | - | 1% | - | 5% | - | - |
| vn12_h5n1 | km17_h7n9 | - | - | - | 1% | - | - | - | - |
| km17_h7n9 | vn13_h5n1 | - | - | - | 1% | - | - | - | - |
| ah15_h9n2 | vn12_h5n1 | - | - | - | 1% | - | 50% | - | - |
| km17_h7n9 | ah15_h9n2 | - | - | - | 2% | - | 50% | - | - |
| pr8_h1n1 | ny04_h3n2 | - | - | - | 2% | - | 5% | - | - |
| cl14_h1n2 | mx12_h3n2 | - | - | - | 2% | - | - | - | - |
| vn12_h5n1 | vn13_h5n1 | - | - | - | - | - | - | - | - |

- HA detects a minor strain of another subtype at 1-2% in every pair
  tried, and separates the two cases cleanly: a sample of one strain
  never had more than one read agreeing on a second HA reference.
- NA detects it down to 5% in two pairs and only at 50% in others: its
  references are further from the simulated segments, so fewer probes
  vote at all.
- The internal genes almost never detect it, at any fraction. Their
  references differ too little: the probes of a single strain are
  already split between them, and the reads of a minor strain vote for
  the same references as those of the major one.
- Two H5N1 of the same clade (`vn12_h5n1` with `vn13_h5n1`) are not
  detected in any segment at any fraction, as expected.

Limits of what this can show: a minor strain around 1% cannot be told
from barcode crosstalk using the reads alone, whatever the statistic
says, and two lineages of the same subtype are not separated by five
subtype references. The thresholds above come from simulated samples
of one strain, not from real runs. On the two real H5N1 samples the HA
and NA agreement matches a single strain (61 of 61 and 272 of 274
reads agreeing, 61.0 and 272.0 expected), while NS of `barcode04`
shows an excess (30 reads agreeing on the H5N1 reference against 6.4
expected) of the size these simulations see only in mixes. With one
sample and no truth, that is an observation, not a detection.

### Not measured

Mixes of three strains, mixes with uneven depth between the segments,
real mixed samples (none with a known composition was available), and
what the choice does to the consensus of an assembler (only the read
ends are scored here).

## 2026-10-31: time and memory at the scale of a real run

flucut on 1,129,506 real Nanopore reads (the three H5N1 runs below,
pooled and replicated), with the complete-segment references (`-r`), 4
threads, measured with `benchmark/scoring/measure.py`:

| reads | wall | CPU | peak memory |
|---|---|---|---|
| 1,129,506 | 34.2 s | 127.2 s | 45 MB |

About 33,000 reads a second, and the memory does not grow with the number
of reads (the counts are per reference, not per read). A typical MinION
influenza run is of this order; the per-tool comparison below is on the
smaller shared benchmark set (32,000 reads), where the tools were run
together on one machine.

## 2026-10-31: three real Nanopore runs, internal priming detected

Three public Nanopore runs of H5N1, amplified with the universal
primers: SRA `SRR36760543`, `SRR36760506`, `SRR36760520` (47,990,
62,780 and 77,520 reads). flucut with `-r` against complete-segment H5N1
references.

**The references must be complete segments, with the UTRs.** A read is
located in a segment by the sequence just after its 5' primer, which in a
full-length (terminal) read is the 5' UTR. The per-isolate records of
these runs (and most influenza GenBank records) are coding sequences
(they start at the ATG, end at a stop codon), without the UTRs: against
them the 5' probe of a terminal read maps nowhere, so only the internally
primed reads (whose probe falls inside the ORF) are located. On
`SRR36760543` that is the difference between classifying 10% of the reads
and 86% of them:

| references | 5' terminal | 5' internal | not located |
|---|---|---|---|
| CDS only (`isolate.fasta`) | 47 | 4,659 | 40,361 |
| complete segments (with UTRs) | 33,668 | 4,603 | 6,796 |

flucut now warns when the references look like coding sequences. The
references used here are the eight segments of one H5N1 isolate deposited
with its UTRs (`QB222556`-`QB222563`, fetched with
`scripts/fetch_references.py`).

**Internal priming, by run** (the 5' origin of the reads, with the
complete-segment references):

| run | reads | 5' terminal | 5' internal | not located | internal share |
|---|---|---|---|---|---|
| SRR36760543 | 47,816 | 33,668 | 4,603 | 6,796 | 12.0% |
| SRR36760506 | 62,623 | 49,814 | 7,373 | 1,661 | 12.9% |
| SRR36760520 | 77,329 | 26,687 | 22,512 | 17,871 | 45.8% |

(internal share = internal / (terminal + internal)). The internal
priming is concentrated in the HA, at nt 1070-1094 of the segment (the
Uni12-like site, the I351K codon), the same site in all three runs; the
other segments show only a few percent. `SRR36760520` is a heavily
primed run (46% of the HA 5' ends internal).

**The consensus** (IRMA FLU-minion; `consensus.tsv`): in every run the
untrimmed reads give the HA artefact codon AAA (Lys), and flucut's
trimmed reads give the correct ATA (Ile) -- as do cutadapt and BBDuk at
these rates. The reads from amplicons started upstream of the site read
ATA (`codons.tsv`); the AAA comes from the primer at the internal site.
So on the consensus the primer-aware tools agree; flucut's addition is to
**detect and quantify** the internal priming (above) and show it per
segment (the coverage by read origin of the report), which the others
do not.

**Speed at the scale of a full run.** The three runs concatenated to
941,255 reads (680 MB gzipped), trimmed with the complete references
(`-r`, 4 threads), took 32 s wall (115 s CPU) and 45 MB of peak memory
(`benchmark/scoring/measure.py`). The memory does not grow with the number of
reads (it is the reference index and the per-thread buffers), so a run of
any size fits in tens of MB; the time is linear in the reads. A typical
Nanopore run of about a million reads is thus trimmed in well under a
minute on a laptop.

## 2026-10-30: a real run (Illumina, SRA SRR34913296)

What was run: `benchmark/public_runs/run-real-illumina.sh` (flucut with
`-p illumina`, IRMA 1.4.0 FLU, minimap2 2.29 and samtools 1.21 of IRMA),
downloaded on 2026-10-30.

The run was chosen from a scan of the 29997 H5N1 HA records of GenBank
(query `"Influenza A virus"[Organism] AND H5N1 AND (segment 4 OR
hemagglutinin) AND 1600:2000[SLEN]`): 109 have AAA (Lys) at the codon of
the Uni12-like site (GLFGAKAG), 29777 ATA (Ile); 8 of the 109 link to
SRA runs, all of the USDA surveillance of H5N1 in dairy cattle
(PRJNA1102327; Illumina NextSeq 2000, paired, 148 bases): SRR31168528,
SRR34913296, SRR37221768, SRR37221769, SRR39413549, SRR39565236,
SRR40141855, SRR40141856.

SRR34913296: A/cattle/CA/25-020784-009-original/2025, 282828 pairs;
references: the 8 segments of its own consensus (PX279895.1-PX279902.1;
HA PX279898.1, with AAA). The Uni12-like site is at 1050-1061 of the
HA (GGCGAAAGCAGG in the consensus), the codon at 1054-1056.

The codon in the reads mapped to the HA (minimap2 -ax sr), by where
their alignment starts (`site_reads.py`):

| reads | starting >= 10 bases before the site | at the site (+-3) | other |
|---|---|---|---|
| untrimmed | ATA 35, AAA 2 | AAA 92, ATA 2 | AAA 129, ATA 1 |
| trimmed by flucut | ATA 35, AAA 2 | AAA 1 | AAA 2 |

The reads from amplicons started before the site show ATA: the AAA of
the consensus comes from the primer, at an internal priming site. The
consensus of IRMA (FLU, paired):

| reads | HA codon | differences from the untrimmed consensus, 8 segments |
|---|---|---|
| untrimmed | AAA (as PX279898.1) | 0 |
| trimmed by flucut | ATA | 1 (the codon) |

flucut wrote 99.1% of the bases (83.1 of 83.9 million); HA mean
coverage 1013 instead of 1018.

With the Nanopore settings (`-w 100`, before `-p` existed), flucut
wrote 80% of the bases and only 10 reads were left over the codon (all
ATA): in a read of 148 bases, the Uni12-like site within the first 100
bases was taken for the primer, and the read cut there. With `-w 10`
and `-w 3`, the same as `-p illumina`.

Not done: the other 7 runs; the pairs of reads are trimmed as two
inputs (a read too short is dropped from one file only: 49 and 59
reads here; IRMA accepted the files).

## 2026-10-30: time and memory, output compressed with libdeflate

What was run: the flucut commands of `benchmark/trimmers/run-speed.sh` (timed by
`benchmark/scoring/measure.py`: wall time, CPU time, peak resident memory) on
the reads of the section below (32000 reads, 43 MB gzipped), with flucut
(output compressed with libdeflate 1.26, level 6, the default) and, for
comparison, with flucut compressing with zlib (level 6); three
runs of each, the median of each column; the same machine (4 cores,
otherwise idle). The other tools were not run again. The trimmed reads
(decompressed) are the same as with zlib, for `-j 1` and `-j 4`.

| flucut | wall s | CPU s | peak MB |
|---|---|---|---|
| libdeflate, 1 thread | 3.79 | 3.64 | 27 |
| libdeflate, 4 threads | 1.62 | 5.00 | 61 |
| libdeflate, 4 threads, 8 references (`-r`) | 1.77 | 5.35 | 78 |
| zlib, 1 thread | 6.81 | 6.41 | 27 |
| zlib, 4 threads | 2.56 | 8.13 | 60 |
| zlib, 4 threads, 8 references (`-r`) | 2.72 | 8.89 | 78 |

By compression level (`--compress-level`; a separate series of three
runs of each, without references; output: the size of the gzipped
FASTQ written, 10^6 bytes):

| compression | 1 thread: wall s | CPU s | 4 threads: wall s | CPU s | output MB |
|---|---|---|---|---|---|
| zlib, level 6 (before) | 6.58 | 6.41 | 2.43 | 7.98 | 41.0 |
| libdeflate, level 1 | 3.28 | 3.14 | 1.28 | 3.76 | 49.1 |
| libdeflate, level 4 | 3.64 | 3.40 | 1.50 | 4.80 | 42.2 |
| libdeflate, level 6 | 3.90 | 3.70 | 1.63 | 4.66 | 39.3 |
| libdeflate, level 9 | 5.56 | 5.34 | 2.26 | 7.10 | 37.2 |

The default is level 6: compared with zlib at the same level, 41% less
time with 1 thread and 33% less with 4, for an output 4% smaller.
Levels 1 and 4 save little more time (with 1 thread 16% and 7% less
than level 6) for a larger output (25% and 7% larger than level 6, both
larger than with zlib); level 9 is 5% smaller than level 6 and takes 43%
longer. With 4 threads the times vary more between runs (in the three
runs of level 6, from 1.34 to 1.74 s wall, from 4.03 to 5.34 CPU s).
## 2026-10-30: the inward extension of the primer alignment

What was run: flucut, as it is and without the
extension of the primer alignment inward at equal cost (the loop after
the choice of the end in `primer_search_end()`, removed for this test
only), scored with `score_reads.py` (template removed, primer kept,
flank kept, internal site kept).

| reads | as it is | without the extension |
|---|---|---|
| IRMA checks (4% errors) | 680, 1819, 7542, 23 | 472, 2136, 7546, 28 |
| barcoded | 267, 1019, 698, 44 | 92, 1311, 701, 55 |
| 12% errors | 5916, 3715, 7662, 101 | 5299, 4585, 7680, 125 |
| 1% errors | 607, 1073, 6457, 1 | 556, 1127, 6421, 5 |

Without the extension, fewer template bases are removed, and more
primer bases (and bases of the internal site) are kept, in every set:
the extension is kept.

## 2026-10-30: time and memory

What was run: `benchmark/trimmers/run-speed.sh` (the commands of
`run-tools.sh`, timed by `benchmark/scoring/measure.py`: wall time, CPU time of
all the processes, peak resident memory of the largest process) on the
reads of the IRMA checks repeated 10 times (32000 reads, 53 million
bases, 43 MB gzipped), with 4 threads where the tool has an option for
it; a machine with 4 cores, otherwise idle.
Barbell on the barcoded reads (`simnb`) repeated 10 times, with flucut,
cutadapt and dorado on them as well.

| tool | wall s | CPU s | peak MB |
|---|---|---|---|
| flucut, 1 thread | 6.68 | 6.42 | 27 |
| flucut, 4 threads | 2.43 | 7.59 | 60 |
| flucut, 4 threads, 8 references (`-r`) | 2.48 | 7.61 | 78 |
| cutadapt, 4 cores | 3.71 | 12.61 | 41 |
| IRMA-core trimmer (1 thread) | 7.47 | 7.19 | 11 |
| BBDuk hdist 2, 4 threads (two passes) | 3.96 | 11.81 | 954 |
| Porechop_ABI tuned, 4 threads | 33.62 | 80.35 | 253 |
| dorado trim, 4 threads | 8.08 | 10.65 | 479 |
| minimap2 + samtools ampliconclip, 4 threads | 15.01 | 25.05 | 125 |

Barcoded reads:

| tool | wall s | CPU s | peak MB |
|---|---|---|---|
| flucut, 1 thread | 7.03 | 6.70 | 27 |
| flucut, 4 threads | 2.50 | 7.89 | 62 |
| cutadapt, 4 cores | 3.77 | 12.95 | 40 |
| dorado trim, 4 threads | 7.71 | 10.59 | 502 |
| Barbell, 4 threads (annotate, filter, trim) | 2.41 | 5.40 | 44 |

The gzip compression of the output (zlib, level 6) is a large part of
the time of flucut: with level 1 (rebuilt for this test only), 4.32 s
wall and 4.03 CPU s with 1 thread, 1.72 s wall with 4, for an output 32%
larger (54 instead of 41 MB); decompressing the input alone takes 0.8 s,
recompressing it with `gzip -6` 7.3 s. Barbell and cutadapt were given
the same gzipped input; Barbell writes uncompressed FASTQ.

## 2026-10-30: the errors in a primer, by error rate of the reads (-e auto)

What was run: `benchmark/simulation/simulate.py` with `--error-rate` 0.01, 0.02,
0.04, 0.08 and 0.12 (the mean of the error rate drawn for each read;
the genome of the IRMA checks, seed 1, 400 reads per segment, without
barcodes; 0.04 gives the reads of the other sections), then flucut
with `-e` from 0.1 to 0.35 (`-j 4`), scored with
`score_reads.py`. With Uni12 (12 bases), 0.1 and 0.15 allow 1 error, 0.2
2, 0.25 and 0.3 3, 0.35 4; with mbtuni-13 (23 bases), 2, 3, 4, 5, 6, 8.

| mean error rate | -e | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|
| 0.01 | 0.1 | 56 | 2486 | 9017 | 85 |
| 0.01 | 0.15 | 57 | 1804 | 8239 | 85 |
| 0.01 | 0.2 | 607 | 1073 | 6457 | 1 |
| 0.01 | 0.25 | 1734 | 483 | 4009 | 1 |
| 0.01 | 0.3 | 1876 | 409 | 3576 | 1 |
| 0.01 | 0.35 | 5693 | 130 | 1070 | 13 |
| 0.02 | 0.1 | 165 | 4034 | 11744 | 114 |
| 0.02 | 0.15 | 172 | 2668 | 10114 | 114 |
| 0.02 | 0.2 | 842 | 1419 | 7451 | 11 |
| 0.02 | 0.25 | 2437 | 622 | 4458 | 5 |
| 0.02 | 0.3 | 2598 | 600 | 4136 | 5 |
| 0.02 | 0.35 | 7370 | 272 | 1306 | 5 |
| 0.04 | 0.1 | 196 | 9283 | 16898 | 227 |
| 0.04 | 0.15 | 224 | 5197 | 13283 | 227 |
| 0.04 | 0.2 | 680 | 1819 | 7542 | 23 |
| 0.04 | 0.25 | 2105 | 801 | 4824 | 3 |
| 0.04 | 0.3 | 2366 | 810 | 4601 | 3 |
| 0.04 | 0.35 | 7912 | 360 | 1400 | 3 |
| 0.08 | 0.1 | 438 | 26381 | 37011 | 548 |
| 0.08 | 0.15 | 531 | 16817 | 28099 | 548 |
| 0.08 | 0.2 | 1296 | 6540 | 14094 | 157 |
| 0.08 | 0.25 | 3609 | 2123 | 6519 | 64 |
| 0.08 | 0.3 | 3847 | 1691 | 5654 | 64 |
| 0.08 | 0.35 | 7904 | 995 | 2346 | 54 |
| 0.12 | 0.1 | 682 | 43164 | 55528 | 1074 |
| 0.12 | 0.15 | 715 | 30292 | 44026 | 1074 |
| 0.12 | 0.2 | 2203 | 14554 | 23210 | 386 |
| 0.12 | 0.25 | 5562 | 5871 | 10360 | 109 |
| 0.12 | 0.3 | 5916 | 3715 | 7662 | 101 |
| 0.12 | 0.35 | 12662 | 1944 | 2414 | 70 |

The error rate of the primer alignments in the first 1000 reads, with
0.2, as measured by `-e auto` (`auto-settings.c`): 0.9, 1.7, 3.0, 5.0 and
6.3% (below the mean of the simulation: the alignments with more errors
than allowed are not found, and the rate counts the read bases aligned).

The rule of `-e auto` (two values, one threshold): 0.2
below a measured rate of 4%, 0.3 from 4% on; it chooses 0.2 for the
reads at 1, 2 and 4%, and 0.3 at 8 and 12%. At 1-4%, 0.2 leaves 1073 to
1819 primer bases and 1 to 23 of the internal site, and removes 607 to
842 template bases; 0.3 would remove about 3 times more template for
about half the primer bases. At 8 and 12%, 0.2 leaves 6540 and 14554
primer bases and 157 and 386 of the internal site; 0.3 leaves 1691 and
3715, 64 and 101, and removes 3847 and 5916 template bases (1296 and
2203 with 0.2). 0.35 removes 2 to 3 times more template than 0.3 at
every rate. The consensus was not assembled for these runs.

## 2026-10-30: flucut with the adapter search

What was run: flucut (adapters searched at the read
ends without a primer, `--adapters nb,rbk,lsk`, the default), `-j 1`,
on the reads of the sections below, scored with `score_reads.py`; on the
barcoded reads, IRMA 1.4.0 FLU-minion with and without the elongation,
compared with `compare_consensus.py`.

| reads | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|
| with barcodes, `--adapters none` | 254 | 2221 | 28539 | 99 |
| with barcodes, adapters | 267 | 1019 | 698 | 44 |
| without barcodes, `--adapters none` | 680 | 1819 | 7542 | 23 |
| without barcodes, adapters | 680 | 1819 | 7542 | 23 |

On the barcoded reads, an adapter was removed at the start of 234 reads
and at the end of 181. The reads without barcodes are trimmed as without
the search (no adapter found). Barbell, on the same barcoded reads:
1883, 445, 4375, 21; dorado trim: 3714, 6452, 360, 27 (below).

The IRMA consensus of the barcoded reads trimmed with the adapter search
is the same as before: with the elongation, 96 and 104 bases missing at
the ends (the primers), no error, ATA at the I351K codon; without it,
219 and 276 missing, no error.

Two settings were changed on the way, both found on these reads:
an adapter with a barcode was first allowed to overhang the read, and
then matched almost anywhere, the part left in the read being mostly
the barcode (Ns): on the reads without barcodes, 194 more template
bases were removed; and after the removal of an adapter, the primer was
first searched in the usual window of 100 bases, where primer-like
sequences of the template were taken for it (1255 template bases
removed): the primer must now lie within 5 bases of the adapter.

Time (3200 reads, one thread): 0.75 s on the barcoded reads, with or
without the search.

## 2026-10-30: flucut, one alignment for the primers at the read ends

What was run: flucut (the search of a primer with
missing outer bases in one alignment instead of one per shorter form),
`-j 1`, on the reads of the next two sections, scored with
`score_reads.py`. IRMA was not run again.

| reads | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|
| without barcodes, before | 882 | 1852 | 7557 | 23 |
| without barcodes, 2f95a40 | 680 | 1819 | 7542 | 23 |
| with barcodes, before | 251 | 2198 | 28685 | 110 |
| with barcodes, 2f95a40 | 254 | 2221 | 28539 | 99 |

Time for the 3200 reads without barcodes, one thread: 0.63-0.71 s
(three runs, load average about 2.5), instead of 1.15-1.35 s.

## 2026-10-30: all the tools (simulated reads with barcodes)

What was run: `benchmark/trimmers/run-tools.sh` as in the next section, on 3200
reads simulated with `benchmark/simulation/simulate.py --barcodes 4` (same genome
and seed defaults as the reads without barcodes; each amplicon carries
at both ends the native barcoding adapter of Oxford Nanopore of one of
NB01-NB04, outside the primers). The flank column counts the adapter,
barcode and random remnant bases. Barbell 0.3.3 (commit 057a902) was
run here, as it needs barcoded reads (see "Barbell" below); the other
versions are those of the next section.

Reads (bases by their true origin, `score_reads.py`):

| tool | written | lost | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102899 | 423867 | 2731 |
| flucut | 3177 | 0 | 251 | 2198 | 28685 | 110 |
| cutadapt | 3184 | 0 | 107913 | 3371 | 29700 | 35 |
| IRMA-core, window 40 | 3200 | 0 | 0 | 102899 | 423785 | 2731 |
| IRMA-core, window 70 | 3199 | 0 | 23 | 80547 | 343053 | 2027 |
| IRMA-core, window 120 | 3200 | 0 | 121 | 13678 | 78267 | 705 |
| BBDuk, hdist 1 | 3200 | 0 | 97 | 17217 | 82495 | 717 |
| BBDuk, hdist 2 | 3200 | 0 | 360 | 12193 | 59862 | 557 |
| Porechop_ABI | 3186 | 7 | 18100 | 48424 | 212979 | 1298 |
| Porechop_ABI, tuned | 3179 | 7 | 30614 | 15361 | 73752 | 693 |
| dorado trim | 3200 | 0 | 3714 | 6452 | 360 | 27 |
| samtools ampliconclip | 3174 | 0 | 159 | 40 | 88 | 1337 |
| Barbell | 3174 | 1 | 1883 | 445 | 4375 | 21 |

(Porechop_ABI split 20 reads at adapters or primers found in their
middle.)

IRMA consensus with the reference elongation, summed over the 8
segments (columns as in the next section). Without the elongation every
tool gives, as without barcodes, 219 and 276 bases missing and no
error.

| tool | missing 5' | missing 3' | beyond the ends or errors | ambiguous | codon |
|---|---|---|---|---|---|
| untrimmed | 0 | 0 | 940 | 2 | ATA |
| flucut | 96 | 104 | 0 | 0 | ATA |
| cutadapt | 96 | 104 | 0 | 0 | ATA |
| IRMA-core, window 40 | 0 | 0 | 932 | 2 | ATA |
| IRMA-core, window 70 | 4 | 0 | 940 | 1 | ATA |
| IRMA-core, window 120 | 72 | 103 | 66 | 0 | ATA |
| BBDuk, hdist 1 | 72 | 58 | 95 | 0 | ATA |
| BBDuk, hdist 2 | 94 | 79 | 0 | 0 | ATA |
| Porechop_ABI | 14 | 60 | 646 | 1 | ATA |
| Porechop_ABI, tuned | 46 | 103 | 229 | 1 | ATA |
| dorado trim | 95 | 104 | 0 | 0 | ATA |
| samtools ampliconclip | 96 | 104 | 0 | 0 | ATA |
| Barbell | 96 | 104 | 0 | 0 | ATA |

What this shows, on these reads:

- **The consensus.** With the elongation, flucut, cutadapt, dorado
  trim, samtools ampliconclip and Barbell give a consensus without
  errors that ends where the primers began (dorado 1 base short of
  that). BBDuk with hdist 2 has no error either, but ends 2 and 25
  bases inside the primer positions. The tools which leave the adapters
  in many reads (IRMA-core, BBDuk with hdist 1, Porechop_ABI) give
  66 to 940 bases beyond the ends or errors.
- **The I351K site.** Here the untrimmed reads give the right codon
  (ATA), unlike the reads without barcodes, but only by a few reads: at
  the middle base of the codon, 158 reads have T and 152 A (without
  barcodes: 137 T, 224 A). The minimap2 alignment of IRMA soft-clips
  the start of the internally primed reads, 67 bases on average after
  the adapter instead of 20 without it, and with it a part of the
  primer bases. After flucut: 157 T, 1 A. The artefact thus depends on
  the library and on chance; the trimmed reads do not.
- **The reads.** flucut removes 251 template bases and leaves 2198
  primer bases; only the k-mer tools (IRMA-core, BBDuk with hdist 1),
  which leave 6 to 47 times more primer bases, and ampliconclip remove
  fewer template bases. Barbell, made for barcoded reads and given the adapter,
  barcode and primer as one query, leaves the fewest primer (445) and
  flank (4375) bases after ampliconclip, at the cost of 1883 template
  bases; dorado, with the kit, removes the adapters best (360 flank
  bases left). flucut leaves 28685 flank bases, at the read ends where it
  finds no primer (the flank before a primer is removed with it):
  flucut does not search the adapters.
  These reads normally reach flucut already demultiplexed and trimmed of
  the barcodes, e.g. by dorado or MinKNOW.

## 2026-10-30: all the tools (simulated reads, without barcodes)

What was run: `benchmark/trimmers/run-tools.sh` (the commands of each tool are
in the script) on the 3200 simulated reads of the IRMA checks; flucut,
cutadapt 5.2, IRMA-core 0.11.0 (trimmer), BBTools
40.05 (BBDuk), Porechop_ABI 0.5.1 (commit 0bc9f17), dorado 2.1.2,
samtools 1.21 and minimap2 2.29 (those of IRMA), IRMA 1.4.0
(FLU-minion); the programs are given to the script in environment
variables.

Reads (bases by their true origin, `score_reads.py`):

| tool | written | lost | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102554 | 127032 | 2698 |
| flucut | 3176 | 0 | 882 | 1852 | 7557 | 23 |
| cutadapt | 3177 | 0 | 102408 | 3037 | 8784 | 25 |
| IRMA-core, window 40 | 3195 | 0 | 77 | 43474 | 75068 | 1105 |
| IRMA-core, window 70 | 3200 | 0 | 130 | 13152 | 22890 | 660 |
| IRMA-core, window 120 | 3200 | 0 | 545 | 13133 | 22914 | 660 |
| BBDuk, hdist 1 | 3194 | 0 | 261 | 12974 | 22826 | 660 |
| BBDuk, hdist 2 | 3194 | 0 | 2977 | 7814 | 15831 | 502 |
| Porechop_ABI | 3182 | 6 | 28349 | 46964 | 62672 | 1389 |
| Porechop_ABI, tuned | 3179 | 6 | 81812 | 9107 | 14313 | 25 |
| dorado trim | 3200 | 0 | 2364 | 4904 | 11772 | 41 |
| samtools ampliconclip | 3173 | 0 | 142 | 30 | 135 | 1549 |

(Porechop_ABI split 11 reads at primers found in their middle.)

IRMA consensus, summed over the 8 segments, with the reference
elongation (`SKIP_E=0`); the codon of the I351K site in the majority
consensus. Without the elongation, every tool gives the same ends (219
and 276 bases missing) and no error. With the elongation, the bases of
the consensus beyond the 5' end of a segment are counted by the
alignment either as bases beyond the end or as errors (equal cost):
the two columns are summed here.

| tool | missing 5' | missing 3' | beyond the ends or errors | ambiguous | codon |
|---|---|---|---|---|---|
| untrimmed | 0 | 0 | 358 | 3 | **AAA** |
| flucut | 96 | 103 | 0 | 0 | ATA |
| cutadapt | 96 | 103 | 0 | 0 | ATA |
| IRMA-core, window 40 | 0 | 0 | 365 | 1 | ATA |
| IRMA-core, window 70 | 84 | 101 | 11 | 0 | ATA |
| IRMA-core, window 120 | 84 | 101 | 11 | 0 | ATA |
| BBDuk, hdist 1 | 84 | 101 | 19 | 0 | ATA |
| BBDuk, hdist 2 | 96 | 101 | 0 | 0 | ATA |
| Porechop_ABI | 14 | 59 | 228 | 1 | ATA |
| Porechop_ABI, tuned | 96 | 103 | 0 | 0 | ATA |
| dorado trim | 96 | 103 | 0 | 0 | ATA |
| samtools ampliconclip | 96 | 103 | 0 | 0 | ATA |

(96 and 103: the 12 and 13 bases of the primers in each segment; 103
and not 104, as an N appended by IRMA to segment 3 matches any base.)

What this shows, on these reads:

- **The consensus.** Every trimming tool removes the I351K artefact.
  With the elongation, six tools give the same consensus as flucut,
  without errors and ending where the primers began: cutadapt, BBDuk
  with hdist 2, Porechop_ABI tuned, dorado trim and samtools
  ampliconclip. The tools which leave primers in many reads (IRMA-core,
  BBDuk with hdist 1) leave 11 to 19 errors at the ends; IRMA-core with
  window 40 and Porechop_ABI with its defaults let the consensus extend
  beyond the segments.
- **The reads.** Among the tools which search the primer sequences,
  flucut leaves the fewest primer and flank bases, with fewer template
  bases removed than all but the k-mer tools (IRMA-core, BBDuk with
  hdist 1), which leave 7 to 23 times more primer bases. samtools
  ampliconclip is the best at the ends (30 primer bases left), with the
  reads mapped to the exact genome they were simulated from (a real
  sample differs from its reference); it leaves 1549 of the 2698 bases
  of the internal priming site, as its primer intervals are at the
  segment ends only.

## 2026-10-30: low coverage (simulated reads)

What was run: `benchmark/trimmers/run-coverage.sh` with the genome of
`make-genome.sh`: 10, 20 and 40 reads per segment, seeds 1 to 3 (other
parameters as in `simulate.py`), the tools of `run-tools.sh` with the
same commands, IRMA 1.4.0 FLU-minion. The
consensus compared is the majority consensus (`A_<gene>.fasta`,
`compare_consensus.py --plain`): the amended consensus of FLU-minion is
all N at these coverages, as it replaces with N the bases supported by
fewer than 50 reads (`MIN_CONS_SUPPORT=50`), whatever the trimming.

Differences from the truth (substitutions, insertions and deletions,
summed over the 8 segments) and the codon of the I351K site:

| reads per segment | seed | untrimmed | flucut | cutadapt | IRMA-core w70 |
|---|---|---|---|---|---|
| 10 | 1 | 4, **AAA** | 2, ATA | 2, ATA | 2, ATA |
| 10 | 2 | 36, **AAA** | 34, ATA | 34, ATA | 34, ATA |
| 10 | 3 | 0, ATA | 0, ATA | 2, ATA | 0, ATA |
| 20 | 1 | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 20 | 2 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA |
| 20 | 3 | 1, ATA | 1, ATA | 1, ATA | 1, ATA |
| 40 | 1 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA |
| 40 | 2 | 0, ATA | 0, ATA | 0, ATA | 0, ATA |
| 40 | 3 | 1, **AAA** | 0, ATA | 0, ATA | 0, ATA |

All the runs assembled the 8 segments. The untrimmed reads give the
artefact in 5 of the 9 runs; every trimming tool removes it. The errors
which remain are the same for the three tools, from the low coverage
itself, except one run (10 reads, seed 3) in which cutadapt has 2 more:
on these reads, the template cut by cutadapt does not change the
consensus measurably, even at 10 reads per segment.

## 2026-10-30: flucut with truncated primers at the read ends

The change: at a read end, a primer is also searched without up to half
of its bases on the outer side (with one error less than its length
allows), and the outermost match near the end is the primer of that end
(before: the match with the fewest errors). Same reads and scoring as
below; flucut before and after the change, default options:

| flucut | written | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|
| before | 3177 | 1280 | 3403 | 10247 | 31 |
| after | 3176 | 882 | 1852 | 7557 | 23 |
| (cutadapt, below) | 3177 | 102408 | 3037 | 8784 | 25 |

The read not written any more is a primer dimer (no template). A first
version allowed the truncated primers as many errors as their length
allows: it removed more template (1910 bases: 8-base truncated forms
with an error matched by chance inside the template of reads without
the primer), hence one error less. The time of the run went from 0.7 s
to 1.3 s (one thread).

## 2026-10-30: tools compared (simulated reads)

What was run: `benchmark/trimmers/run-tools.sh` on the 3200 simulated reads of
the IRMA checks (`work/sim`), flucut (default
options), cutadapt 5.2, IRMA-core 0.11.0 (trimmer), IRMA 1.4.0
(FLU-minion, as it is and with `SKIP_E=0`). The commands are in the
script:

- cutadapt: `-e 0.2 --revcomp -n 2 -m 1 -g AGCRAAAGCAGG
  -a CCTTGTTTCTACTGATCACGCGT` (both primers, not anchored, as the
  reads have flanking bases; both orientations);
- IRMA-core trimmer: the two forms of Uni12 and the tailed Uni13 as
  primers, `--p-kmer-length 12` (the length of Uni12; MIRA-NF uses 14
  for custom primers, longer than Uni12), `--p-fuzzy`, windows
  `--p-restrict` 40 (the MIRA-NF default for custom primers) and 70.
  MIRA-NF itself does no primer trimming for influenza Nanopore reads
  ("Flu-ONT experiment type does not need primers").

Reads (bases by their true origin, see `score_reads.py`):

| tool | written | lost | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102554 | 127032 | 2698 |
| flucut | 3177 | 0 | 1280 | 3403 | 10247 | 31 |
| cutadapt | 3177 | 0 | 102408 | 3037 | 8784 | 25 |
| IRMA-core, window 40 | 3195 | 0 | 77 | 43474 | 75068 | 1105 |
| IRMA-core, window 70 | 3200 | 0 | 130 | 13152 | 22890 | 660 |

IRMA consensus, summed over the 8 segments (`_elong`: with the
reference elongation); the codon of the I351K site in the majority
consensus of HA:

| run | missing 5' | missing 3' | beyond 5' | beyond 3' | errors | ambiguous | codon |
|---|---|---|---|---|---|---|---|
| untrimmed | 219 | 276 | 0 | 0 | 0 | 2 | **AAA** |
| untrimmed_elong | 0 | 1 | 140 | 208 | 11 | 10 | **AAA** |
| flucut | 219 | 276 | 0 | 0 | 0 | 0 | ATA |
| flucut_elong | 96 | 104 | 0 | 1 | 0 | 0 | ATA |
| cutadapt | 219 | 276 | 0 | 0 | 0 | 0 | ATA |
| cutadapt_elong | 96 | 104 | 0 | 1 | 0 | 0 | ATA |
| IRMA-core w40 | 219 | 276 | 0 | 0 | 0 | 1 | ATA |
| IRMA-core w40_elong | 0 | 0 | 128 | 218 | 18 | 10 | ATA |
| IRMA-core w70 | 219 | 276 | 0 | 0 | 0 | 0 | ATA |
| IRMA-core w70_elong | 84 | 102 | 0 | 1 | 11 | 4 | ATA |

(The 1 base beyond the 3' end with the elongation is an N appended by
IRMA to segment 3.)

What this shows, on these reads:

- **The consensus**: cutadapt is as good as flucut (the same consensus,
  without errors, 12 and 13 bases short at the ends with the
  elongation). The IRMA-core trimmer leaves primers and flanks in many
  reads (its 12-mers need an exact or one-mismatch match, which
  Nanopore errors often break): with the elongation its consensus has
  errors, and with window 40 it extends into flanks. Every trimming
  tool removes the I351K artefact: the primer bases left at the site
  (1105 of 2698 at most) stay a minority.
- **The reads**: cutadapt removes 80 times as many template bases as
  flucut (102408 against 1280): its non-anchored 5' primer cuts
  wherever Uni12 matches with 2 errors, also deep inside a read; 166
  reads lose more than 50 bases each, among them 21 complete HA reads
  cut at the I351K site (about 1100 bases each), and reads of PA, PB1
  and PB2. With 400 reads per segment this does not change the
  consensus; it reduces the coverage, which matters at low coverage
  and for the frequencies of the variants (not measured yet).
- **flucut's own errors**: the 1280 template bases are mostly from 15
  internally primed HA reads (about 68 bases each) which begin inside
  the primer: the partial primer was not found, and a Uni12-like
  sequence 55 bases after the site (HA 1145-1157, `AGCAACGAGCAGG`,
  edit distance 2) was taken as the primer, as it is within the window
  of 100 bases. At the internal site, flucut leaves 31 primer bases,
  cutadapt 25.

### Barbell

Not run: its custom mode does not fit a single primer per end without
barcodes. With one query per end it stops ("For now we only support
'groups' if you only have one query, just add a 'random' second query");
with the two forms of Uni12 as the left queries and a decoy second
right query differing in one base (its documented workaround), it set
the flank error cutoffs to 0 (left) and 4 (right) and annotated 66
matches in the 3200 reads (none on the 12 exact reads of
`testdata/reads.fastq`); with `--flank-max-errors` 1 to 4, at most 49
reads with the right primer, while the left flank (11 bases) matched
all over the reads at 4 errors (7038 matches). Barbell finds the
flanks around a barcode (adapter and primer) and is meant for barcoded
reads: the fair comparison needs reads simulated with the adapters and
barcodes of a kit (from the kit definitions of Barbell), with
`adapter + barcode + primer` queries, and `--use-extended` (described
as applying to kits). Barbell 0.3.3, commit 057a902.

## 2026-10-30: read-level scores of flucut (simulated reads)

`benchmark/scoring/score_reads.py` on the reads of the IRMA checks (3200 reads;
`work/sim`), flucut, default options, and with
`--trim terminus -r` the genome. Bases by their true origin (see
`score_reads.py`):

| reads | written | lost | template removed | primer kept | flank kept | internal site kept |
|---|---|---|---|---|---|---|
| untrimmed | 3200 | 0 | 0 | 102554 | 127032 | 2698 |
| flucut | 3177 | 0 | 1280 | 3403 | 10247 | 31 |
| flucut --trim terminus | 3177 | 0 | 1035 | 73185 | 10681 | 31 |

The 23 reads not written are the primer dimers (no template). The
flanking bases kept are mostly at read ends without a primer (reads
broken in the middle, reads with one primer), where nothing can be
trimmed by position. The 31 bases of the internal site kept come from
internally primed reads whose Uni12 primer was not found (more errors
than allowed). With `--trim terminus`, the conserved termini are kept
by design (primer kept).

## 2026-10-30: length check (simulated reads)

flucut with `-r` the genome, on the reads of the IRMA checks: for the
HA (KF918483.1, 1779 bases), 209 of 340 complete amplicons are shorter
than 90% of the reference, most at 670-679 bases (the length from the
internal site at 1078 to the end of the segment, between the primers:
1779 - 1077 - 12 - 13 = 677); in the other segments, at most 1 (PB2:
1 of 338, at 730-739). Without references, the log lists the peaks
2310-2319, 860-869, 1000-1009, 1380-1389, 2200-2209, 1540-1549,
670-679 and 1750-1759: the eight segments, and the internal amplicons
of HA, more frequent than the complete HA (152 against 80 reads in
those bins), as the simulation starts 60% of the HA reads at the site.

## 2026-10-30: speed of the classification against references

What was run: flucut on the 3200 simulated reads of the IRMA checks
below (`work/sim/reads.fastq.gz`), one thread (`-j 1`), with no
references, with the 8 segments of the genome (`-r genome.fasta`), and
with 80 references (the genome 10 times, renamed); with the k-mer index
(default) and with `--exhaustive-search`. Wall-clock time of the whole
run, two runs each, on the 4-core machine of the benchmark.

| references | no `-r` | k-mer index | exhaustive |
|---|---|---|---|
| 8 | 0.68-0.72 s | 0.76-0.79 s | 2.0-2.2 s |
| 80 | | 1.1-1.2 s | 14.0-16.4 s |

The outputs with the index and exhaustive are identical (compared
byte by byte, decompressed), with 8 and with 80 references. Without the
exhaustive search for the read ends without a candidate, 47 read ends
(of about 5800) were not located by the index (reads with an error in
each 10-mer of the probe); with it, none.

## 2026-10-30: IRMA checks (simulated reads)

What was run: `benchmark/trimmers/run-irma-checks.sh` (see `README.md`), on the
genome of `make-genome.sh` (downloaded 2026-10-30), with the defaults of
`simulate.py` (seed 1, 400 reads per segment, 3200 reads, 239 of them
started at the internal site of HA).

Versions: IRMA 1.4.0 (commit 1311c81),
IRMA-core 0.11.0, IRMA-viz 0.2.2, LABEL 0.7.2; module FLU-minion.

Runs: `raw` (untrimmed), `flucut` (default trimming), `notags` (the same
with `--no-tags`), `terminus` (`--trim terminus -r` the genome); each
with FLU-minion as it is and with `SKIP_E=0` (`_elong`).

### The I351K site

The codon of the site in the plain (majority) consensus of HA:

| run | codon |
|---|---|
| raw, raw_elong | **AAA** (Lys: the artefact) |
| flucut, notags, terminus (both modes) | ATA (Ile: the truth) |

Untrimmed, at the middle base of the codon 61% of the reads carry the A
of the primer and 37% the T of the template (IRMA allele table of the
raw run); the majority consensus calls AAA, the amended consensus an
ambiguity (W). With flucut the site is the truth in all runs. With 0.6
of the HA reads internally primed (a simulation parameter, not a
measured share), the untrimmed reads reproduce the published artefact.

### Tags in the read titles

`flucut` and `notags` give the same IRMA read counts and the same
amended consensus in all 8 segments, with both configurations: IRMA
accepts the tags. `--no-tags` stays an option, not the default.

### The segment ends

Bases of the true segment missing (or beyond it) at each end of the
amended consensus, and errors:

| run | 5' end | 3' end | errors |
|---|---|---|---|
| any input, FLU-minion as it is | 20-45 missing | 20-58 missing | none (raw: 2 ambiguous at the HA site) |
| raw_elong | 0-28 **beyond** the truth | 13-32 beyond | 1-6 insertions per segment, ambiguous bases |
| flucut_elong | 12 missing | 13 missing | none (segment 3: one N appended at the 3' end) |
| terminus_elong | complete | complete | 1 ambiguous base per segment; segment 2: 1 substitution; segments 3 and 4: one N appended |

- With FLU-minion as it is, IRMA does not extend the consensus beyond
  its references: the same 20-58 bases are missing at the ends whatever
  the trimming, so keeping the termini changes nothing.
- With the elongation, the consensus of the flucut reads ends exactly
  where the primers began (12 and 13 bases short), without errors; the
  untrimmed reads extend it into flanks and primer tails, with
  insertions.
- Keeping the termini (`--trim terminus`) gives complete ends, but the
  bases there are the primer's: the 4th base is an ambiguity (R) in all
  segments, from the degenerate Uni12 primer (the even mix of A and G
  is a simulation assumption), and in segment 2 the 3' terminus of PR8,
  `CCTTGTTCCTACT`, is overwritten by the primer, `CCTTGTTTCTACT` (real
  sequences, no assumption). This supports removing every primer by
  default.

### Not yet measured

The other tools of `TOOLS.md`, other shares of internal priming, and other error
rates. (Real data is measured: the three Nanopore runs and the Illumina run above.)
