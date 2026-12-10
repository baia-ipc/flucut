# Consensus site against the reads

How the consensus of an assembly reads at one site of a gene, and what
the reads carry there, class by class. The site is found by the
conserved peptide that begins right after it (the anchor), so it can be
located even where the site itself is called wrongly. With the default
settings it is the haemagglutinin cleavage site, found by the fusion
peptide `GLFGA` that begins HA2.

For each sample the evaluation measures:

- **the consensus of each arm** (two or more IRMA runs of the same
  sample, e.g. on all reads and on the 5' terminal reads only): the motif
  before the anchor, whether the reading frames before and after the
  site agree, and how the motif reads (`multibasic`, `monobasic`,
  `frameshifted`, `ambiguous`, `truncated`, `other`);
- **the reads of each flucut class** (`full`: the 5' terminal reads, flucut's `terminal_5p`; `internal_5p`, `internal_3p`,
  `deletion`, `fragment`, `unplaced_amplicon`, `unplaced_fragment`), mapped to the consensus of the first arm: how many cross
  the site, the majority motif of the class that crosses it (the motif
  of the reads), how often the reads carry an insertion or a deletion
  at the site and in a control window of the same width upstream, depth
  around the site, where the reads begin and end, and the gaps inside
  them;
- **what IRMA itself called** around the site (insertions, deletions,
  variants), and **the deletion junctions** of the mapping check placed on
  the consensus, with whether each removes the site.

Nothing is assembled and flucut is not run. Only the reads of each
class are mapped (minimap2 `map-ont`), and the mapping is read as it is
produced and not kept.

## Run

```bash
code/studies/consensus_site_vs_reads/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/consensus_site_vs_reads/inhouse_nanopore
```

| step | what it does |
|---|---|
| `consensus` | per sample: the site in the consensus of each arm, IRMA's tables around it, the deletion junctions (about a second per sample) |
| `reads` | per sample: the site in the reads of each class (the slow step: `JOBS` samples at a time, `THREADS` threads of minimap2 each; under a minute for a sample of half a million reads) |
| `tables` | the tables of the run, gathered from the per-sample tables |
| `summary` | `results/summary.tsv` |
| `figures` | `results/figures/` |

The settings (`settings.yaml`) give the site (gene, segment, anchor,
residues kept, the reading-frame check, what counts as multibasic), the
arms (the dataset column of each), the read classes and the class the
motif of the reads is taken from, the thresholds and windows, and the
dataset columns copied into the per-sample table.

## What the dataset must give

| column | |
|---|---|
| `sample` | required |
| one column per arm (`settings.yaml`, `arms`) | an IRMA output directory; by default `irma_dir` (all reads) and `irma_full_templates_dir` (the 5' terminal reads only) |
| `flucut_classes_dir` | the reads flucut wrote by class (`--by-category`: `*.terminal_5p.fastq.gz`, `*.internal_5p.*`, ...), with flucut's `summary.tsv` |
| `classifier_dir` | the output of the amplicon classifier: `classifier_summary.json` gives the deletion junctions and `references.fasta` the references they are given on |
| `run`, `barcode`, `chemistry`, `subtype` | copied into the per-sample table (`settings.yaml`, `sample_columns`); chemistry colours the figures |

## Results

| file | content |
|---|---|
| `by_sample/<sample>/` | the per-sample tables: `consensus_motifs.tsv`, `irma_site.tsv`, `deletion_junctions.tsv`, `read_summary.tsv`, `read_motifs.tsv`, `site_depth.tsv`, `read_ends.tsv`, `read_junctions.tsv` |
| `samples.tsv` | one row per sample: the dataset's columns, flucut's reads by class and their shares, for each arm the motif (`motif_a`, `nt_a`), its reading (`reading_a`, `amended_a` for the amended consensus) and frame shift (`shift_a`); the reads over the site by class (`spanning_*`); the motif of the reads (`truth`, its support and state: `established`, `weak`, or `no reads` below `min_spanning`); the indel rates at the site and in the control window; `reads_minus_consensus_nt` (the modal length of the reads over the site minus that of the consensus); whether each arm carries the residues of the reads (`agrees_a`); depth by class; where the reads begin; the deletion junctions and the share of their reads whose deletion covers the site; IRMA's calls within `near` bases |
| `consensus_motifs.tsv`, `read_summary.tsv`, `junctions.tsv` | the per-sample tables of the same names, gathered |
| `site_depth.tsv.gz`, `read_ends.tsv.gz`, `read_gaps.tsv.gz`, `irma_site.tsv.gz` | the same for the larger tables |
| `motifs_seen.tsv` | every motif seen in a read of the spanning class, with its reads and samples |
| `summary.tsv` | one row per measured quantity, with the group it is measured over (arm, reading, chemistry, class), the samples and the value |
| `figures/` | `motifs_found`, `arms_against_reads`, `depth_by_class`, `ends_and_junctions`, `error_against`, `indel_rate` (PDF and PNG) |

## How the site and the motif of the reads are measured

- **The site in a consensus.** The consensus is translated in its three
  frames and searched for the anchor; that gives the first base after
  the site. The `motif_residues` before it, read in the frame of the
  anchor, are the motif, the last `codons` of them the site itself. The
  frame is checked against the start codon of the gene (the first ATG
  opening a stop-free frame of `min_orf_codons` codons): in an intact
  gene the distance from it to the anchor is a multiple of three, so
  one or two bases more or less mean the consensus gained or lost bases
  in between (`frameshifted`). The amended consensus is searched again,
  as IRMA applies its called indels to it.
- **The motif of the reads.** For every read whose alignment covers the
  site and the anchor, the read's own bases over the site are taken
  from the alignment, insertions kept with the base they follow and
  deletions missing, and read back in whole codons from the anchor. The
  majority over the reads of the spanning class is the motif of the
  reads; with fewer than `min_spanning` reads there is none. An arm
  agrees with the reads when it carries the same residues and the reads
  have the same number of bases over the site as its consensus. An arm
  after the first is compared through the first, whose coordinates the
  reads are counted in.
- **The modal length** of the reads over the site and in the control
  window is the most frequent one. Where two lengths are equally
  frequent, the one met first in the reads is taken, so it can depend
  on the order of the reads. This happens only in a class with few
  reads, and the per-sample table takes its numbers from the spanning
  class only.
- **Deletion junctions.** The clusters of the mapping check (at least
  `junctions.min_reads` reads) are placed on the consensus of the first
  arm by a global alignment of their reference to it. A junction covers
  the site when one side lies before it and the other after it.

Tests: `make test` in `code/studies`.
