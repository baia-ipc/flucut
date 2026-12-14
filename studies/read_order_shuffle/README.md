# Read order

flucut chooses the reference of each segment from probes taken in the
first 2000 reads of a file, and the subtype and the primer scheme from
the first reads as well. The first reads of a Nanopore run need not
resemble the others (a different mix of segments, shorter or longer
amplicons). This evaluation asks whether another order of the same reads
changes the choice.

For each sample all the reads are put in `seeds` random orders
(settings, default 10), and flucut is run on the first `run_reads` reads
of each (default 20000, more than flucut looks at to choose the
references, the subtype and the scheme). It is also run on the first
`run_reads` reads of the files as they are (`order`). The choices in the
random orders are compared with the choice in the order of the file.
The reads of a folder of files (the chunks MinKNOW writes) are taken in
the order of the number that ends each file name.

By default one sample of each sequencing run is studied (`samples_per_run`).

## Run

```bash
code/studies/read_order_shuffle/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/read_order_shuffle/inhouse_nanopore
```

| step | what it does |
|---|---|
| `jobs` | `work/jobs.txt`: a line for each sample and arm (`order`, `seed1` ...) |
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
| `sample`, `reads_1` | required (a FASTQ file, gzip or not, or a folder of them; no space in either) |
| `platform` | optional; samples of another platform than the one in the settings (default `nanopore`) are left out |
| `run` | optional; the sequencing run, for `samples_per_run` |

## Results

| file | one row per |
|---|---|
| `reference_choice.tsv` | sample and segment: the reference in the order of the file, in how many random orders it was the same or different, the other references and their largest difference (edits over length, global alignment) |
| `subtype_choice.tsv`, `scheme_choice.tsv` | sample: the subtype (or primer scheme) in the order of the file and in the random orders |
| `read_lengths.tsv` | sample: read lengths (mean, median, 10th and 90th percentile) of all reads and of the first `first_reads` |
| `summary.tsv` | the totals, with what each counts |

Tests: `make test` in `code/studies`.
