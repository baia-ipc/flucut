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
  base: `benchmark/simulation/simulate.py`): flank or primer tail, primer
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
on its own against the truth (`benchmark/scoring/score_reads.py`):
template bases removed, primer, tail and flank bases kept, reads lost and
split.

## Run

```bash
code/studies/trimming_comparison/run.sh \
    --settings code/studies/trimming_comparison/settings/primer_scheme.yaml \
    datasets/public_protocol_runs/dataset.yaml \
    results/trimming_comparison/public_protocol_runs
```

| step | what it does |
|---|---|
| `trim` | every sample with every arm, in `work/trim/<arm>/<sample>/`; `results/arms.tsv`: each arm's program, its checksum and options |
| `compare` | each arm against the first: `results/<first>_vs_<arm>/files.tsv` (one row per input file), `by_group.tsv` (summed by group), `reads/<file>.tsv` (every read that differs, with its classes) |
| `score` | on a dataset with a truth: `results/scores.tsv`, each arm on each sample |

`THREADS` (per flucut run) and `JOBS` (runs at once) set the parallelism.

## Settings

The arms are given by a settings file (`--settings`); those used so far
are in `settings/`:

| file | arms |
|---|---|
| `primer_scheme.yaml` | the scheme of influenza A and B given (`uni12-mbt13+ibv-ga2`) against the scheme chosen from the reads (`-s auto`) |

```yaml
arms:                      # the first arm is compared with each other
  - name: fixed_scheme
    options: [-s, uni12-mbt13+ibv-ga2]
  - name: auto_scheme
    options: [-s, auto]
    # flucut: /path/to/flucut   (another program; default: the repository's)
group_by: protocol         # the dataset column the comparisons are summed by
end_region:                # outer bases searched for the terminus (no truth)
  default: 160
  illumina: 60
```

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair (compared as two files, `<sample>_1` and `<sample>_2`) |
| `truth` | on simulated datasets: the directory of `simulate.py` (`truth.tsv.gz`) |
| `platform` | `illumina` selects the shorter end region |
| `flucut_options` | options added to every arm's for that sample (e.g. `-p illumina`) |
| the `group_by` column | the groups of `by_group.tsv` |

`virus` in `dataset.yaml`: the comparison without a truth is defined for
the termini of influenza A only.

Tests: `make test` in `code/studies`.
