# Simulated influenza B reads

Reads of the influenza B multisegment RT-PCR, simulated with the primers
of the IBV-GA2 cocktail (Zhou et al. 2014: six pairs for the eight
segments, each designed for one or two of them), with the origin of every
base known (`truth.tsv.gz`). They test what is particular to influenza B:
a primer's bases are the segment's own sequence only in the segments it
was designed for, so a trimmer must keep them there and remove them
everywhere else.

## The genomes

Three genomes at graded distances from flucut's built-in influenza B
references (`genomes.tsv`: strain, lineage, the accessions of the eight
segments, why it was chosen):

| genome | strain | lineage |
|---|---|---|
| `b_brisbane_60_2008` | B/Brisbane/60/2008 | Victoria |
| `b_usa_13_2017` | B/USA/13/2017 | Yamagata |
| `b_great_lakes_1739_1954` | B/Great Lakes/1739/1954 | before the two lineages diverged |

The lineage of B/USA/13/2017 is read from its HA (the record does not
name one): `why` in `genomes.tsv`. Each record is a complete segment
beginning and ending with the conserved termini of influenza B;
`genomes/<genome>.records.tsv` gives, for each record, its segment,
length and the mismatches in its termini (one is accepted: the HA and NA
of B/Great Lakes/1739/1954 end in `...TTACTACC`; in the simulation the
bases under a primer come from the primer, so this changes nothing).
`genomes/<genome>.fasta` are the records as downloaded from NCBI nuccore
(B/Brisbane/60/2008 on 2026-11-27, the others on 2026-11-28).

## The reads

`read-simulation simulate --virus b`,
for every genome, mean error rate (1, 4, 8%), share of the amplicons
primed at their terminus by the primer pair of other segments
(`--wrong-pair-share` 0 or 0.3) and seed (1 to 5): 90 samples of 3,200
reads (400 per segment), in `readsets/<sample>/`. 30% of the HA reads start
at the HA position most similar to the primer of its left end
(`--internal-share 0.3 --first-site`).

`samples.tsv`: `sample` (`<genome>_e<rate>_w<share>_s<seed>`), `genome`,
`strain`, `lineage`, `error_rate`, `wrong_pair_share`, `seed`, `reads_1`,
`truth`. Both paths are read from the root of the data tree: `reads_1` is
`datasets/simulated_influenza_b/readsets/<sample>/reads.fastq.gz`, `truth`
the directory `datasets/simulated_influenza_b/readsets/<sample>` (with
`truth.tsv.gz`, `genome.fasta`, `site.tsv`). The samples are listed
genome by genome in the order of `genomes.tsv`.

## How it was made

`make_dataset.sh [<data root>]` downloads the genomes
(`read-simulation make-genome-set --virus b`) to
`references/simulated_influenza_b/genomes/`, simulates the reads and
writes `samples.tsv`; what is already there is not made
again. The reads here were simulated on 2026-11-28 with `simulate.py` of
flucut commit `f7cd017`; made again on 2026-11-29 with the scripts of commit `25806d28`
into an empty directory, all 90 gave the same reads, truth and sites,
base for base, and the downloaded genomes the same sequences
(`make-genome-set` writes headers of its own:
`<accession> Influenza B virus (<strain>) segment <n>`).
