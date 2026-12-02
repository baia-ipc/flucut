# Chosen reference identity

flucut places the reads of each segment on one reference of its set,
chosen by the votes of probes taken from the first reads. On simulated
reads the genome they come from is known, so the choice can be compared
with the best one available: for each sample and segment, the identity
of the reference flucut chose to the segment of the genome, against the
identity of the closest reference of the same set.

The identity is 1 - edits / length of the segment, from a global
alignment (edlib). The references compared are the records of the set
flucut used (named in its `flucut_summary.json`) of the dataset's type
and of the segment's gene.

## Run

```bash
code/studies/chosen_reference_identity/run.sh \
    code/datasets/simulated_influenza_b/dataset.yaml \
    results/studies/chosen_reference_identity/simulated_influenza_b
```

| step | what it does |
|---|---|
| `choose` | flucut on the reads of every sample, with `--virus` of the dataset; its summary and log in `work/flucut/<sample>/` (the trimmed reads are not kept) |
| `identity` | `results/identity.tsv` |

`THREADS` (per flucut run) and `JOBS` (runs at once) set the parallelism.
A settings file may give `options:` (a list) added to flucut's options.

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair |
| `truth` | required: the directory of `read-simulation simulate`, whose `genome.fasta` (with `segment <n>` in each header) is the genome of the reads |

`virus` in `dataset.yaml` gives `--virus` and the numbering of the
segments.

## Results

`results/identity.tsv`, one row per sample and segment:

| column | |
|---|---|
| `segment`, `gene`, `accession` | the segment of the genome |
| `closest_reference`, `closest_identity` | the closest record of the set (of equally close ones, the last by name) |
| `chosen_reference`, `chosen_identity` | the record flucut chose (`NA` if it chose none) |
| `chosen_is_closest` | `yes` if the chosen record is as close as the closest |

Tests: `make test` in `code/studies`.
