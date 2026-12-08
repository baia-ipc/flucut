# DIPScan-corrected consensus

Does DIPScan's correction of a consensus sequence do better than leaving
the reads with an internal deletion out of the assembly? Three consensus
sequences are made for each sample and compared:

| arm | what it is |
|---|---|
| `irma_before` | IRMA (module FLU, paired reads) on the raw reads |
| `dipscan` | the `irma_before` consensus corrected by DIPScan: it maps the reads, finds the deletions and masks (N) or corrects the bases that belong to the deleted genomes; only the segments it corrects change |
| `irma_after` | IRMA on the reads of flucut (`-p illumina --by-category --deletions keep`) without the category `deletion` |

On **simulated reads** the truth is known, so each arm is scored against
the genome the reads were made from. On **real reads** there is no truth:
the arms are compared with each other, column by column, and with the
deletions published for the sample.

## Run it

```bash
cd <repository>
# simulated reads: 11 genomes x 10 mixtures, 110 samples
JOBS=3 THREADS=2 studies/dipscan_corrected_consensus/run.sh \
    datasets/simulated_illumina_deletions/dataset.yaml \
    <results>/dipscan_corrected_consensus/simulated_illumina_deletions
# public Illumina runs
JOBS=3 THREADS=4 studies/dipscan_corrected_consensus/run.sh \
    datasets/public_illumina_runs/dataset.yaml \
    <results>/dipscan_corrected_consensus/public_illumina_runs
```

Add step names to run only those (`... irma_before dipscan`). A step skips
what exists, so a run that stopped continues where it was. Needs IRMA,
Nextflow with Java 17 or later and apptainer (for DIPScan; see
`tools/dipscan/README.md`), flucut, and the Python environment of the
studies. IRMA's scratch folder is `IRMA_TMP` (default `work/irma_tmp`).

## Steps

| step | what it does | output |
|---|---|---|
| `irma_before` | IRMA on the raw reads of each sample (an IRMA run the dataset gives as `irma_before_dir` is read, not made again) | `work/irma_before/`, `results/consensus/irma_before/` |
| `dipscan` | one DIPScan run on all samples, with the `irma_before` consensus to correct; the corrected segments replace those of IRMA | `work/dipscan/`, `results/consensus/dipscan/`, `results/tables/dipscan_segments.tsv` |
| `flucut` | flucut on the reads of each sample (not for a sample with `irma_after_dir`) | `work/flucut/` |
| `irma_after` | IRMA on the reads of flucut without the category `deletion` (or the run of `irma_after_dir`) | `work/irma_after/`, `results/consensus/irma_after/` |
| `score` | each arm against the truth (datasets with `truth_genomes`) | `results/tables/scores.tsv`, `positions.tsv` |
| `compare` | the arms against each other; with `labels`, against the published deletions | `results/tables/comparison_*.tsv`, `labels_vs_consensus.tsv` |
| `summary` | the tables by arm and mixture band and by sample, the failures and the time of each step | `results/tables/scores_summary.tsv`, `by_sample.tsv`, `failures.tsv`, `timings.tsv` |

A sample on which IRMA, flucut or DIPScan fails is listed in
`failures.tsv` and left out of that arm; the run goes on.

The consensus of each arm is one FASTA file per sample, one record per
segment in the order of DIPScan's reference genome, named
`<sample> <reference record>` (the form DIPScan reads). The IRMA consensus
is IRMA's amended consensus; a segment IRMA did not assemble is a single N.

## Scoring (simulated reads)

The segment with the deletion of each sample (PB2, PB1 or PA) is aligned
with the truth, the full genome. Only the columns the `irma_before`
consensus reaches are scored, the first 12 and last 13 bases of the
segment left out, so that the three arms are judged on the same columns
(DIPScan adds bases of its reference at the ends of a segment, which are
cut off). By arm and band of the mixture (share of the reads from the
deletion genome: 0%, 10-40%, 50-90%), `scores_summary.tsv` gives:

- `carries_deletion`: samples whose consensus lacks at least half of the
  deleted stretch;
- the DI-specific substitutions (bases only the deletion genome has):
  `kept` (the base of the deletion genome), `masked` (N), `mixed` (a
  mixed-base code), `corrected` (the base of the full genome), `other`;
- `errors`: columns with another base, a deleted column, a mixed code
  without the full base, and inserted bases; `junction_errors`: those
  within 60 bases of the ends of the deleted stretch; `n`: columns with N.

`by_sample.tsv` has one row per sample with the main measures of each arm
side by side. The truth and how it was made: `datasets/
simulated_illumina_deletions/README.md`.

## Comparison without truth

For each sample and segment, the consensus of `dipscan` and `irma_after` is
aligned with that of `irma_before`. A column is changed in an arm if it has
another character than `irma_before`: to N, to a mixed code, to another
base, to a gap, or from N or a mixed code to a base. `comparison_segments.tsv`
also counts the columns changed in both arms to the same character
(`both_same`), to different characters (`both_different`) and in one arm
only. `comparison_positions.tsv` lists the changed columns.

`labels_vs_consensus.tsv` (runs with the resource `labels`) gives, for each
segment and arm, the gaps of 150 bases or more of the consensus against
DIPScan's reference, as stretches of the reference, and how many lie within
20 bases at both ends of a breakpoint pair DIPScan published, next to the
curators' flag.

## Files

| path | what it is |
|---|---|
| `run.sh`, `settings.yaml`, `report.yaml` | the steps, their settings, the HTML report |
| `scripts/` | `fasta_io.py`, `layout.py`, `alignment.py` (helpers); `irma_consensus.py`, `dipscan_consensus.py` (consensus files); `scoring.py`, `score_arms.py` (truth); `compare_arms.py`, `compare_labels.py` (comparison); `tables.py`, `summary.py` (tables) |
| `tests/` | unit tests on toy sequences: `python -m pytest tests` (with `eval-tools/irma-before-after` on `PYTHONPATH`) |

The datasets: `datasets/simulated_illumina_deletions` and
`datasets/public_illumina_runs` (each with its own README).
