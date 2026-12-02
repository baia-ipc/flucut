# Trimmed consensus

Does trimming with flucut change the consensus of a sample? And does
leaving out the reads of genomes with an internal deletion? IRMA
assembles each sample three times: from the raw reads, from the reads
trimmed by flucut, and from the trimmed reads without the read pairs of
which a read is in flucut's class `deletion`. The consensus of the
trimmed reads is compared with that of the raw reads, and the one of the
deletion-free reads with that of the trimmed reads. The tables of what
flucut reports when trimming (type, segments, read ends, classes, bases
removed, cleavage site, internal priming sites) come with them.

## Run

```bash
code/studies/trimmed_consensus/run.sh \
    code/datasets/dipscan_surveillance_runs/dataset.yaml \
    results/studies/trimmed_consensus/dipscan_surveillance_runs
```

| step | what it does |
|---|---|
| `trim` | flucut with the sample's `flucut_options`, the two read files as two inputs (`JOBS` samples at a time, `THREADS` threads each); then the trimmed reads without the pairs with a deletion read (`scripts/drop_deletion_pairs.py`) |
| `irma` | IRMA, module FLU, on the three sets of reads of each sample, one run at a time with `THREADS` processors (about 10 minutes per run of 2 million read pairs). IRMA on the raw reads does not depend on flucut: with `REUSE_IRMA_RAW=<earlier output>` the earlier run of each sample is copied if it is IRMA 1.4.0, module FLU, and saw as many reads as the sample's files hold (`results/irma_raw_reused.tsv`); otherwise it is made again |
| `compare` | the consensus sequences of two sets aligned end to end (edlib, global); bases present at one end only are counted, every other difference is listed with its codon and residue in the main reading frame (the longest open reading frame of the first sequence) |

## What the dataset must give

`samples.tsv`: `sample`, `reads_1`, `reads_2` (paired reads) and
optionally `flucut_options` (e.g. `-p illumina`); the program `irma`
(IRMA's `IRMA` script) under `tools:`.

## Results

| file | content |
|---|---|
| `flucut/<sample>/` | flucut's reports (`flucut_summary.json`, `flucut_report.html`, `summary.tsv`, `lengths.tsv`, `flucut.log`) and `no_deletions_counts.tsv` (records read and written per file, pairs left out) |
| `flucut_runs.tsv` | per read file: type, segments, read ends by origin, reads by class, bases removed, cleavage site, internal sites and markers |
| `flucut_segments.tsv` | per read file and segment: reference chosen, depth, shares of the depth from internal and deletion reads |
| `flucut_internal_sites.tsv` | the internal priming sites flucut lists |
| `consensus/<sample>/<set>/` | IRMA's consensus of each segment and `READ_COUNTS.txt` (sets `raw`, `trimmed`, `no_deletions`) |
| `consensus_segments.tsv` | per sample, pair of sets and segment: lengths, end bases in one sequence only, differences |
| `consensus_differences.tsv` | one row per difference: position, bases, kind, codon and residue |

The column `run` of the tables names the sample.
