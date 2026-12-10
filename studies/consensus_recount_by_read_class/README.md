# Consensus recount by read class

Leaving the reads with an internal deletion out of an assembly changes
its consensus at some positions. This evaluation asks how much of that
change is carried by the deletion reads that look most like
amplification artefacts, those whose junction lies near a primer, and
whether the deletion reads carry the alleles of the 5' terminal reads:

- **Recount.** At each position where the consensus of all reads (A)
  differs from that of the 5' terminal reads only (B), the reads of A are
  counted again from IRMA's own alignment, without the deletion reads
  with a primer-proximal junction, and called with IRMA's rules. The
  change *survives* if the recount still gives A's call, and is *undone*
  if it gives B's.
- **Alleles by read class.** At each position, the majority allele of
  the 5' terminal reads against that of the deletion reads, split into
  those with a primer-proximal junction and the others; for pairs of
  changed positions of a segment at most 500 bases apart, the main
  two-position haplotype of each class.

Nothing is mapped, assembled or trimmed: the evaluation reads the IRMA
runs of both assemblies, flucut's reads by class and the junctions of
`deletion_junction_features`. About half an hour for 100 samples.

## Run

```bash
code/studies/consensus_recount_by_read_class/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/consensus_recount_by_read_class/inhouse_nanopore
```

| step | what it does |
|---|---|
| `recount` | `consensus_recount.tsv`, one row per changed position, and `haplotype_pairs.tsv` (`JOBS` samples at a time) |
| `summary` | `consensus_recount_summary.tsv` and `read_class_summary.tsv` |

`settings.yaml` names the pair of the changes table, the proximal
distances and IRMA's thresholds.

## What the dataset must give

`samples.tsv`, one row per sample:

| column | |
|---|---|
| `sample` | required |
| `irma_uncut_dir` | IRMA on all the trimmed reads with the deletion reads left whole (A), with its alignments and `tables/<segment>-variants.txt`. The default arm cuts those reads at the junction, which empties the class this evaluation counts |
| `irma_full_templates_dir` | IRMA on the 5' terminal reads only (B) |
| `flucut_classes_dir` | the same reads written by flucut by class (`--by-category`), with one `*.deletion.fastq.gz` |

Resources:

| resource | |
|---|---|
| `consensus_changes` | one row per changed position: `sample_id`, `pair`, `segment`, `gene`, `irma_name`, `class` (`base_changed` or a mixed-base change), `kind` (`substitution`, `indel`, ...), `pos_before`, `pos_after` (the position in A and in B), `before`, `after` (the calls of A and B) |
| `deletion_junctions` | the `by_sample` directory of `deletion_junction_features`: the junctions of each sample with their distances to the primers, and the junction of each read |

## How the recount is made

At each position the reads of A are taken from IRMA's alignment of A, at
the position in A's consensus; each read is put in its flucut class, and
each deletion read gets the junctions the mapping check found in it. A
deletion read is primer-proximal if one of its junctions has a
breakpoint within the proximal distance of an internal priming site of
its sample or of a terminal primer; a deletion read in which no junction
was found is kept. A, C, G, T and deletions are counted over all reads,
and again without the primer-proximal deletion reads; both are called
with IRMA's rules for the amended consensus (N below `min_support` reads
for the majority base; an ambiguity code for a minority allele at
`min_ambig` of the reads or more, deletions included in the total, if
IRMA called that allele as a variant at the position in A or B). The
recount of all reads must give A's call; where it does not, the position
is counted apart. Indels are not recounted. It is a recount of IRMA's
alignment, not a new assembly: the remaining reads are not realigned.

## Results

| file | content |
|---|---|
| `consensus_recount.tsv` | one row per changed position: the recount, the calls without the primer-proximal deletion reads at each proximal distance, the outcome, and the alleles of each read class |
| `consensus_recount_summary.tsv` | the outcomes by kind of change, at each proximal distance |
| `haplotype_pairs.tsv` | the main two-position haplotype of each read class, for pairs of changed positions |
| `read_class_summary.tsv` | positions and pairs where each class of deletion reads has the majority allele or haplotype of the 5' terminal reads; the median share of each class carrying A's base |

## Scripts

| script | role |
|---|---|
| `scripts/recount_reads.py` | the recount and the alleles by read class |
| `scripts/recount_summary.py` | the two summaries |
| `scripts/irma_calls.py` | a consensus call from allele counts, with IRMA's rules |

Tests: `make test` in `code/studies`.
