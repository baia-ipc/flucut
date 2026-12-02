# Deletion share against labels

flucut puts the reads whose two ends lie far apart on a segment into its
class `deletion`, and reports per segment the share of the depth they
make. This evaluation sets that share beside labels of the same segments
made without flucut: a curators' flag (deletion seen or not) and a
deletion caller's breakpoints and estimated share of deletion genomes.
On reads of fragments the share is that of the reads crossing a
junction, not a share of genomes.

## Run

```bash
code/studies/deletion_share_vs_labels/run.sh \
    code/datasets/dipscan_surveillance_runs/dataset.yaml \
    results/studies/deletion_share_vs_labels/dipscan_surveillance_runs
```

| step | what it does |
|---|---|
| `trim` | flucut with the sample's `flucut_options` on its read files; `results/flucut_*.tsv` (see `trimmed_consensus`) |
| `compare` | `results/deletion_reads.tsv` |

## What the dataset must give

`samples.tsv`: `sample`, `label` (its name in the labels), `reads_1` and
optionally `reads_2` and `flucut_options`. The resource `labels`: one row
per sample and segment, with the columns `sample`, `segment` (`MP` is
read as `M`), `manual_defective` (the curators' flag, 0 or 1),
`dipscan_breakpoints`, `dipscan_delvg_share` and `dipscan_deletions` (the
caller's breakpoints, share of deletion genomes and deletions).

## Results

`deletion_reads.tsv`, one row per sample and segment: flucut's deletion
share in each read file, the mean depth, and the labels (`NA` where the
labels have no row).
