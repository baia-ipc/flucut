# Consensus by deletion handling

Reads with an internal deletion (deletion reads, from defective
interfering or DI genomes) change the consensus an assembler builds. This
evaluation assembles each sample with IRMA four ways, which differ only
in what is done with the deletion reads, and compares the consensus
sequences:

| arm | reads given to IRMA |
|---|---|
| A | all reads, the deletion reads whole (`flucut --deletions keep`) |
| B | the full templates only (`--by-category`, class `full`) |
| C | all reads, each deletion read cut at its junctions into its flanks (`--deletions cut`) |
| D | all reads except the deletion reads |
| E | not an assembly: the consensus of C corrected column by column from the read classes (below) |

E has no counterpart that judges against all reads but the deletion reads: it is the correction of
`irma-before-after correct` ([consensus correction](../../eval-tools/irma-before-after/docs/correction.md)),
from the full templates.

On real samples no consensus is known to be right, so the arms are
compared with each other: each arm against A, every pair of arms, and A
against C judged by the two arms without deletion reads (B and D). On
simulated samples the truth is known, and each arm is scored against it
(step `truth`).

## Run

```bash
code/studies/consensus_by_deletion_handling/run.sh \
    code/datasets/simulated_nanopore_di_mixtures/dataset.yaml \
    results/studies/consensus_by_deletion_handling/simulated_nanopore_di_mixtures/run
```

| step | what it does |
|---|---|
| `trim` | flucut twice on each sample: `--deletions keep --by-category` (the reads of arms A, B, D) and `--deletions cut` (arm C) |
| `assemble` | IRMA (module of the settings, `FLU-minion`) on the reads of each arm, `JOBS` samples at a time with `THREADS` processors each; its working files in `IRMA_TMP` (default `work/irma_tmp`) |
| `correct` | arm E: `irma-before-after correct --min-full 30` on the IRMA run of C, with the classes of the reads from amplicon-classifier (run here on the raw reads, unless the dataset gives `classifier_dir`) |
| `left_out` | the reads B leaves out (deletion, internal and all other classes) mapped with minimap2 to the consensus of A, and their bases counted |
| `compare` | B, C and D each against A, column by column, every difference given a class (`scripts/compare_sample.py`) |
| `tables` | the tables over all samples (below) |
| `full_depth` | how often the majority of n full templates of B is not B's call, by subsampling the well-covered columns (seeded) |
| `truth` | every arm scored against the truth; only for a dataset with the resource `truth_genomes` |
| `figures` | the depth along each segment, arm A against B, C, D, one figure per sample |
| `summary` | `results/summary.tsv`: the measured quantities, from the tables |

A sample whose flucut output or IRMA run of an arm exists (in the output
directory, or given by the dataset) is not trimmed or assembled for it
again, so an interrupted run goes on where it stopped.

**Another flucut, some samples.** `FLUCUT` names the flucut program;
a dataset whose `samples.tsv` holds only some of the samples (its paths
absolute or relative to the new dataset file) runs only those:

```bash
FLUCUT=/path/to/flucut JOBS=4 THREADS=2 \
code/studies/consensus_by_deletion_handling/run.sh my_subset/dataset.yaml \
    my_output trim assemble correct truth
```

`run-subset.sh` (beside `run.sh`) makes such a
subset of `simulated_nanopore_di_mixtures` and runs these steps.

## What the dataset must give

`samples.tsv`, one row per sample:

| column | |
|---|---|
| `sample`, `reads_1` | required: the raw reads (a FASTQ file or a directory of them) |
| `flucut_options` | options of flucut for the sample |
| `classifier_dir` | amplicon-classifier's output on the raw reads of the sample (arm E takes the classes of the reads from it); without it, `correct` runs amplicon-classifier on `reads_1` |
| `processed_dir` | the sample folder of sample-runner: the deletion junctions of its `classifier/` place the differences relative to a junction |
| `subtype`, `chemistry` | written into the tables; the full-template depth is also given for each chemistry |
| `genome`, `mixture`, `variant` | simulated samples: the genome, the % of reads from the DI genome, and `none`, `di` or `di2` |
| `flucut_classes_dir`, `flucut_deletions_cut_dir` | flucut's outputs made elsewhere (reads by class; reads with the deletion reads cut): read, not made |
| `irma_dir`, `irma_full_templates_dir`, `irma_deletions_cut_dir`, `irma_no_deletion_reads_dir` | the IRMA runs of arms A, B, C, D made elsewhere: read, not made |
| `irma_log_path`, `flucut_dir` | with `irma_dir`: its log (with the measures of GNU time), and the trimmed reads it was assembled from; the reads by class made here are checked to be the same reads |

Resources (all optional): `classifier_reference_panel` (the references
the classifier mapped to; for the junction test of the signature),
`deletion_junction_table` (the `junctions.tsv.gz` of
`deletion_junction_features`, for the junction test of the signature),
`truth_genomes` (simulated samples: `genomes.tsv` with
`<genome>.full.fasta` beside it; see
`datasets/simulated_nanopore_di_mixtures`). Program: `irma`.

`settings.yaml`: the IRMA module, whether IRMA's intermediate files are
kept, the codon read in every arm (`site_codon`: a segment and the
peptide that precedes the codon) and the seed of `full_depth`.

## How the arms are compared

**Columns and kinds.** The plain consensus of two arms are aligned
globally (free end gaps, N and IUPAC codes matching their bases); in
each column the amended consensus tells what IRMA reported. A difference
is a substitution, an indel (a long indel from 20 columns), a base
becoming N or the reverse, a mixed-base code appearing, going or
changing, or a length difference at an end (`scripts/compare.py`).

**Classes.** Each difference gets one class, by rules tried in order
(`scripts/attribution.py`): other subtype assembled, low depth (fewer
than 50 reads agree on one side), DI genome assembled (a long indel with
depth), junction misalignment in A (within 20 bases of a junction of
the classifier, with signs that the bases come from reads aligned across
it), mixed-base call changed, base changed, segment end extended.

**Minority-allele shift.** At each differing column a Fisher's exact
test compares the minority allele among the kept and the left-out reads;
the p-values of the single-base differences of an arm, over all samples,
are corrected by Benjamini-Hochberg, and a shift is beyond noise at
q < 0.01.

**A against C, judged by B and D.** Each difference between A and C
(not explained by depth) is looked up in B and in D, which hold no
deletion read: which of A and C does each side with (`judge_a_c.py`)?

**The junction signature.** At a column where A calls a base that C does
not, is it the base found at the same distance on the far side of a
junction? Tested on the junction table and on IRMA's alignment of A, the
reads carrying A's base that run across a junction (`junction_signature.py`).

**Reading frames.** The main reading frame of each segment in every arm:
full, or ended early by a stop (`check_orfs.py`).

**Arm E.** `irma-before-after correct` counts, in IRMA's alignment of C,
the reads of deletion genomes (reads the mapping calls `deletion`, whole
or as flanks) apart from the full templates. Where their majorities
differ, the full templates decide if at least 30 of them cover the
column (a mixed-base code only from 50); with fewer, C's call is kept
and the column flagged. Nothing is masked with N (rule and options in
the correction's own documentation). E is judged like the other arms
(`score_correction.py`).

**Against the truth.** The amended consensus of the segment with the
deletion is aligned with the full genome; the termini under the primers
are not scored. Per sample and arm: errors (another base, a deleted or
inserted base, a mixed-base code without the true base), those inside
the deleted stretch near its ends, N, the reading frame, whether the
second deletion entered the consensus, and at each position where the
DI genome differs, whether the consensus has the full genome's base, N,
a mixed-base code or the DI genome's base (`scoring.py`).

## Results

| file | content |
|---|---|
| `results/samples/<sample>/` | per sample: `flucut_keep/`, `flucut_cut/`, `irma_A` ... `irma_D` (those made here), `irma_E` (with `corrections.tsv`, `segments.tsv`), `left_out_reads/`, `compare_B` ... `compare_D` |
| `results/tables/samples_{b,c,d}.tsv` | per sample: read classes, differences by kind and class, N, IRMA time and memory, the codon of the settings in both arms |
| `results/tables/segments_{b,c,d}.tsv`, `differences_{b,c,d}.tsv`, `ranges_{b,c,d}.tsv` | per segment, per differing column (with `shift_q`, `shift_beyond_noise`), and the columns merged into ranges |
| `results/tables/pairs.tsv` | every pair of arms, per sample and segment: differences by kind |
| `results/tables/judge_a_c.tsv` | each difference between A and C and the verdict of B and of D |
| `results/tables/junction_signature.tsv`, `junction_signature_summary.tsv` | the signature, per column and summed |
| `results/tables/orfs.tsv` | the main reading frame of every segment of every arm |
| `results/tables/correction_judge.tsv`, `correction_bias.tsv`, `correction_summary.tsv` | arm E judged by B and D; the positions where B or D differ from A, in C and E; E's changes per segment |
| `results/tables/full_template_depth.tsv` | wrong and tied draws by depth and group of columns |
| `results/tables/scores.tsv`, `positions.tsv`, `scores_summary.tsv` | against the truth: per sample and arm, per DI-specific position, and by arm, band of mixtures and DI genome |
| `results/summary.tsv` | the measured quantities |
| `results/figures/` | `depth/<sample>.{pdf,png}`, `full_template_depth.{pdf,png}` |

## Scripts

`scripts/layout.py` says where every file is; `irma-before-after`’s `irma_output.py` reads an
IRMA run; `compare.py`, `attribution.py`, `junctions_of_classifier.py` compare
two consensus sequences; `across_reads.py`, `signature.py` test the
junction signature; `scoring.py` scores a consensus against the truth. Tests: `make test` in
`code/studies`.
