# Reference set comparison

flucut finds the primers, the subtype and the markers of a sample with the
help of reference sequences. By default it uses a large built-in set
(influenza A and B, complete segments). This evaluation runs flucut on
every sample of a dataset with different reference sets and tabulates what
changes:

| set | flucut option | what it is |
|---|---|---|
| `builtin` | none | flucut's default set |
| `irma_panel` | `-r references/irma_seed_panel/irma-flu-references.fasta` | the 31 influenza A sequences of IRMA 1.4.0 (coding sequences, with the untranslated regions of the built-in donors added; made by `code/scripts/irma_references.py`) |
| `none` | `-r off` | no references |

The sets are listed in `settings.yaml`; a set can be added there. The first
one is the set the others are compared with. The IRMA panel holds influenza
A only, so a sample where the built-in set finds influenza B is not run with
it: its rows say `skipped_virus`.

## Run

```bash
code/studies/reference_set_comparison/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/reference_set_comparison/inhouse_nanopore
```

`FLUCUT` is the flucut program (default: `bin/flucut` of the repository),
`THREADS` the threads of each run and `JOBS` the samples run at once. A run
that has finished is not repeated, so an interrupted study can be started
again.

| step | what it does |
|---|---|
| `run` | flucut on every sample with each set; only the summary and the log are kept, in `work/flucut/<set>/<sample>/` |
| `collect` | the three tables in `results/` |

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair |
| `platform` | `nanopore` or `illumina` |
| `flucut_options` | options for that sample |

A sheet without `flucut_options` is run with the options that
`settings.yaml` gives for its platform (`platform_options`; Illumina:
`-p illumina`), the platform being the one of the sheet or
`platform_default`. A sheet whose reads are not stored (reads simulated
when needed) cannot be run.

## Results

`results/per_sample.tsv`: one row per sample and set. `status` is `run`,
`skipped_virus` or `missing` (flucut gave no summary). The columns are what
flucut reports: the virus, subtype (and its HA and NA), state, segments
expected, found and complete, reads and bases in and written, reads with
both primers, one primer and none, the ends by kind (terminal, internal,
unknown, left and right, and `ends_unknown` their sum), the internal
priming sites (their number and `end:reference:position:reads`), the warnings
of the log, the number of reference sequences used, and one column
`marker_<name>` per marker with the value called (`-`: none).

`results/differences.tsv`: one row per sample. For each set other than the
first, the columns start with the set's name: whether the two runs could be
compared, the subtype and the segments found and complete with a
`_changed` flag, the difference (set minus first set) in reads and bases
written, in unknown ends and in internal sites, and the number and names of
the markers whose value changed.

Without references (`none`) flucut does not place the ends or call the
subtype, so those values are `NA` and a difference in them is `NA` too,
not counted as a difference in the end counts; the subtype and the segments
found count as changed.

`results/summary_by_dataset.tsv`: for each comparison, the samples compared
and how many differ in each respect, and in any.

Tests: `make test` in `code/studies`.
