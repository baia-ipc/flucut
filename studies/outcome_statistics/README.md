# Outcome statistics

Statistics of outcomes that other evaluations measured on the samples
of a dataset. The samples of one sequencing run are not independent
(the chemistry, the date and often an error are shared by the whole
flow cell), so each statistic takes the runs into account:

- **intervals**: for each proportion over the samples, the exact
  (Clopper-Pearson) 95% interval, and beside it a percentile bootstrap
  interval in which whole runs are drawn with replacement;
- **model**: an outcome of each sample against a property of the sample
  (e.g. the consensus frameshifted at the cleavage site, against the
  chemistry), with depth as a covariate, as a logistic regression, with
  standard errors robust to clustering by run, with a random intercept
  per run, without the samples whose property is not recorded, with the
  reads as depth instead, and as Fisher's exact test on runs;
- **tests**: Fisher's exact test of a minority-allele shift at each
  position of a table of consensus differences, computed again from its
  allele counts and corrected by Benjamini-Hochberg over several
  families of positions. The p-values must give back those of the table,
  and the q-values and calls of its main family those it carries: an
  independent check of its correction.

Nothing is measured again: the tables come from the dataset, which also
defines what is computed on them.

## Run

The statistics run in R, in an environment of their own (once):

```bash
mamba env create -p .conda/outcome_statistics \
    -f code/studies/outcome_statistics/envs/outcome_statistics.yml
```

then

```bash
code/studies/outcome_statistics/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/outcome_statistics/inhouse_nanopore
```

| step | writes |
|---|---|
| `intervals` | `proportion_intervals.tsv` |
| `model` | `chemistry_model.tsv`, `chemistry_groups.tsv`, `chemistry_model.txt` |
| `tests` | `fisher_fdr_positions.tsv`, `fisher_fdr_summary.tsv` (about two minutes for 200,000 tests) |

R is that of `.conda/outcome_statistics` beside the repository, or the
`Rscript` named by `STATISTICS_R`; it runs with the environment's own
packages only. `settings.yaml` gives the resamples and the seed of the
bootstrap, the quadrature points of the mixed models and the levels of
the tests. The exact package versions are written to
`run_info/r_environment.txt`.

## What the dataset must give

The column `run` (the sequencing run of each sample), and the resource
`reported_statistics`: a YAML file defining the statistics on tables the
dataset names as further resources. See
`code/datasets/inhouse_nanopore/reported_statistics.yaml` for a complete
example.

- `proportions`: a list, each with `name`, `table` (a resource with
  one row per sample of the dataset, column `sample_id`; empty: the
  samples of the dataset), `among` (a filter choosing the samples of the
  denominator), `event` (a filter choosing those counted) or
  `event_table` with `event` (the samples having a row of that resource
  that passes the filter), and the texts `numerator_is`,
  `denominator_is` and `source`, copied into the table.
- `chemistry_model`: the `table` and the `outcome` filter; the
  `property` (a column of the dataset), its `reference` level, its
  level `unrecorded`, and the `term` name of the other levels; the
  `depth` column of the table and the `reads` column of `reads_table`;
  the columns whose `medians` are given by group; and the labels of the
  table of groups (`outcome_name`, `outcome_label`, `outcome_noun`,
  `exposed_label`, `group_label`, `depth_name`).
- `tests`: the `table` (with the columns `sample_id`, `class`, `kind`,
  `alleles_a`, `alleles_b`, `minority_allele`, `shift_p`, `shift_q`,
  `shift_beyond_noise`), its `families` and `subsets` (each a list of
  terms `<class>`, `<class>:<kind>,...` or `all`), the `main_family`
  whose correction the table carries, and the columns of the table
  copied into `fisher_fdr_positions.tsv` (`positions`).

A filter is `<column> in <value>,<value>` or `<column> not in <value>`,
several joined by `; `.

## Results

| file | content |
|---|---|
| `proportion_intervals.tsv` | one row per proportion: numerator, denominator, percent, Clopper-Pearson interval, run-resampled interval (empty where every or no sample has the outcome), runs in the denominator and with the outcome, and the texts of the definition |
| `chemistry_model.tsv` | one row per model and term: log-odds, standard error, odds ratio with its 95% interval (profile likelihood for the mixed models, Wald otherwise), p, and notes (the standard deviation of the run effect, warnings) |
| `chemistry_groups.tsv` | samples and runs by property and outcome, with the medians of depth, reads and the other columns |
| `chemistry_model.txt` | the printed fits of the mixed models, with their warnings |
| `fisher_fdr_summary.tsv` | one row per family: positions tested, samples, how many pass at raw p and at BH q, for each subset too |
| `fisher_fdr_positions.tsv` | one row per position of the main family: the columns of the table, p, BH q, and the calls |

Tests: `make test` in `code/studies`.
