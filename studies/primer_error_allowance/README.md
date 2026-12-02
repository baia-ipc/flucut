# Primer error allowance

How many errors should flucut allow in a primer? Allowing more finds the
primers of reads with sequencing errors, and more chance matches of part
of a primer. This evaluation runs flucut on the first reads of each
sample with each value of the settings (`-e`), and counts what it finds:
reads with a primer at their start, reads written as internally primed,
bases removed, and how many of the reads which begin with a conserved
segment terminus keep their primer found. Those reads carry a primer, so
they are the ones the search must not miss; the chance matches are at
most the other reads with a primer found.

## Run

```bash
code/studies/primer_error_allowance/run.sh \
    code/datasets/illumina_amplicon_runs/dataset.yaml \
    results/studies/primer_error_allowance/illumina_amplicon_runs
```

| step | what it does |
|---|---|
| `sweep` | the first `reads` reads of the first file of each sample, and flucut on them with its `flucut_options` and each value of `errors` |
| `table` | `results/error_sweep.tsv` (`scripts/sweep_table.py`) |

`settings.yaml` gives the values (`errors`: 0.2, 0.15, 0.1, 0.05) and the
number of reads (`reads`: 200,000).

## What the dataset must give

`samples.tsv`: `sample`, `reads_1` and optionally `flucut_options` (e.g.
`-p illumina`).

## Results

`error_sweep.tsv`, one row per sample (column `run`) and value: reads,
reads with a primer found and their share, the share written as
internally primed, the share of bases removed, the reads starting at a
conserved terminus and the share of them with the primer found, and the
share of the other reads with a primer found.
