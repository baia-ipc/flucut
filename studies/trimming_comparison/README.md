# Trimming comparison

Runs flucut on the same reads in two or more ways, and compares the
trimmed reads read by read. An *arm* is a flucut program with its
options; arms usually differ by options of one build (`-s auto` against a
fixed scheme, two values of `-e`, `--deletions keep` against `cut`), but
an arm can name another program.

flucut cuts reads and does not change their bases, so every written read
is a piece of its input read. For each input read, the bases kept by the
first arm and by another arm are located in it, and the bases kept by one
and not the other are classed by what they are:

- **with a truth** (simulated reads, whose truth gives the origin of every
  base: `read-simulation simulate`): flank or primer tail, primer
  terminus, primer bases at an internal priming site, template;
- **without one** (sequenced reads): by where they lie against the
  conserved terminus found at that end of the input read by an alignment
  independent of flucut (edlib, at most two errors, in the outer 160
  bases, 60 for Illumina): outward of it (flank or tail), the terminus,
  inward of it (template). Bases at an end where no terminus is found are
  `unlocated`; bases between two written pieces are `interior`. This
  `template` class is approximate: a base the alignment places just
  inside the terminus is counted as template, and at an internal priming
  site there is no terminus to place it against.

`removed_*` counts the bases the first arm keeps and the other removes;
`kept_*` the other way round. On simulated reads every arm is also scored
on its own against the truth (`read-simulation score-reads`):
template bases removed, primer, tail and flank bases kept, reads lost,
reads of one amplicon written in several pieces (`split_wrongly`) and
reads of two amplicons left whole (`not_split`). The primer bases which
are not the template (those of an internally primed read, and those of a
primer of other segments, `read-simulation simulate --wrong-pair-share`) are also
counted by kind of read of the truth (full, internal, wrong_pair,
broken, ...), in the reads and still there after the trimming.

Where the dataset has replicates (seeds of a simulation), the scores are
summarised over them: mean, standard deviation and range per condition.

## Run

```bash
code/studies/trimming_comparison/run.sh \
    --settings code/studies/trimming_comparison/settings/primer_scheme.yaml \
    code/datasets/public_protocol_runs/dataset.yaml \
    results/studies/trimming_comparison/public_protocol_runs
```

| step | what it does |
|---|---|
| `trim` | every sample with every arm, in `work/trim/<arm>/<sample>/`; `results/arms.tsv`: each arm's program, its checksum and options |
| `compare` | each arm against the first: `results/<first>_vs_<arm>/files.tsv` (one row per input file), `by_group.tsv` (summed by group), `reads/<file>.tsv` (every read that differs, with its classes) |
| `score` | on a dataset with a truth: `results/scores.tsv`, each arm on each sample (`<sample>:<arm>`; with `untrimmed: true`, the untrimmed reads too), and `results/kept_by_kind.tsv`, the primer bases which are not the template by sample, arm and kind of read |
| `summary` | with `summary` in the settings: `results/summary.tsv`, one row per sample and arm, and `results/summary_by_condition.tsv`, over the replicates |
| `manuscript` | with `table` in the settings: the summary by condition as a LaTeX table, `results/manuscript/summary_by_condition.tex` |

`THREADS` (per flucut run) and `JOBS` (runs at once) set the parallelism.

## Settings

The arms are given by a settings file (`--settings`); those used so far
are in `settings/`:

| file | arms |
|---|---|
| `primer_scheme.yaml` | the scheme of influenza A and B given (`uni12-mbt13+ibv-ga2`) against the scheme chosen from the reads (`-s auto`) |
| `references.yaml` | the built-in references (the default), none (`-r off`) and the genome the reads were simulated from; the summary counts the reads split |
| `influenza_b.yaml` | influenza B: every primer base removed (`--virus b -r off`), the primers and references of influenza B (`--virus b`), the primers of both types with the same references (`--virus both`); summary over the seeds and its table |

```yaml
arms:                      # the first arm is compared with each other
  - name: fixed_scheme
    options: [-s, uni12-mbt13+ibv-ga2]
  - name: auto_scheme
    options: [-s, auto]
    # flucut: /path/to/flucut   (another program, relative paths to the
    #                            settings file; default: the repository's)
    # references_from: truth    (-r with the genome of the simulation, or
    #                            the name of an arm before this one: the
    #                            reference file that arm used)
group_by: protocol         # the dataset column the comparisons are summed by
end_region:                # outer bases searched for the terminus (no truth)
  default: 160
  illumina: 60
untrimmed: false           # true: score the untrimmed reads too
summary:                   # optional (datasets with a truth)
  columns: [genome, error_rate, seed]  # the dataset columns naming a sample
  replicate: seed          # optional: summarise over this column
  measures: [template_removed, primer_not_template_kept]
table: ...                 # optional: see scripts/summary_table.py
```

A measure of the summary is a column of `scores.tsv`, or
`primer_not_template_in`, `primer_not_template_kept` and
`primer_not_template_removed_share` (from `kept_by_kind.tsv`; `NA` for
the untrimmed reads). The table gives, per condition, the mean and range
of chosen arms and measures; its caption is a template of the settings
in which the reads per sample, the replicates and the number of samples
in which two arms agree are filled in from the results.

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair (compared as two files, `<sample>_1` and `<sample>_2`) |
| `truth` | on simulated datasets: the directory of `read-simulation simulate` (`truth.tsv.gz`, `genome.fasta`) |
| the `summary` and `table` columns | the conditions of a simulation (e.g. `genome`, `error_rate`, `seed`) and the titles of the table's blocks |
| `platform` | `illumina` selects the shorter end region |
| `flucut_options` | options added to every arm's for that sample (e.g. `-p illumina`) |
| the `group_by` column | the groups of `by_group.tsv` |

`virus` in `dataset.yaml`: the comparison without a truth is defined for
the termini of influenza A only.

Tests: `make test` in `code/studies`.
