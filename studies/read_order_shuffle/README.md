# Read order

flucut chooses the reference of each segment from probes taken in the
first 2000 reads of a file, and the subtype and the primer scheme from
the first reads as well. The first reads of a Nanopore run need not
resemble the others (a different mix of segments, shorter or longer
amplicons). This evaluation asks whether another order of the same reads
changes the choice.

For each sample the reads are put in `seeds` random orders (settings,
default 10) and flucut is run on each; it is also run on the file as it
is (`order`) and on its first reads alone (`first`, `first_reads`
reads, default 2000). The choices of the random orders are compared with
the choice in the order of the file.

## Run

```bash
code/studies/read_order_shuffle/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/read_order_shuffle/inhouse_nanopore
```

| step | what it does |
|---|---|
| `jobs` | `work/jobs.txt`: a line for each sample and arm (`order`, `first`, `seed1` ...) |
| `run` | flucut on each line, its summary and log kept in `work/flucut/<sample>/<arm>/` (the trimmed reads are not kept); a run already done is not repeated |
| `lengths` | `results/read_lengths.tsv`: length of the reads (mean, median, 10th and 90th percentile) of the first reads and of all reads |
| `compare` | the tables of `results/` below |

`THREADS` (per flucut run) and `JOBS` (runs at once on each machine) set
the parallelism. `HOSTS` lists machines that share the disk of the
repository (names for `ssh`, default this machine): the runs are shared
among them, each machine running `JOBS` at once.

```bash
HOSTS="srvlxhpc2 srvlxhpc4" JOBS=10 THREADS=2 \
  code/studies/read_order_shuffle/run.sh <dataset.yaml> <output dir>
```

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required (FASTQ file, gzip or not; no space in either) |
| `platform` | optional; samples of another platform than the one in the settings (default `nanopore`) are left out |

## Results

| file | one row per |
|---|---|
| `reference_choice.tsv` | sample and segment: the reference in the order of the file, in how many random orders it was the same or different, the other references, their largest difference (edits over length, global alignment), and the reference chosen from the first reads alone |
| `subtype_choice.tsv`, `scheme_choice.tsv` | sample: the subtype (or primer scheme) in the order of the file, in the random orders and from the first reads |
| `segment_values.tsv` | sample, segment and measure (share of deletion reads, of 5' and 3' internal reads): the value in the order of the file and the range over the random orders |
| `first_reads_mix.tsv` | sample and segment: the share of the bases placed on the segment by all reads and by the first reads alone |
| `read_lengths.tsv` | sample: read lengths of all reads and of the first reads |
| `summary.tsv` | the totals, with what each counts |

Tests: `make test` in `code/studies`.
