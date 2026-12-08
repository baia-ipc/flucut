# What the marker reading costs

Wall-clock time of flucut with and without the amino-acid marker search
(`--markers on`, the default, and `--markers off`), on Illumina and
Nanopore reads. `run.sh` times every configuration on every data set;
its first lines say how to call it.

## Setup

The commands run on four processors chosen as the quietest of one NUMA
node (`taskset`, `-j 4`), with inputs and outputs in `/dev/shm`: one
warm-up run, then rounds in an order turned by one place per round. A read
is searched for the markers of its segment only when it is placed on a
segment.

Data sets (public runs, `datasets/public_runs/readsets`):

| set | run | reads |
|---|---|---|
| `h5n1_illumina` | SRR39413549 (H5N1) | 0.62 M pairs |
| `h7n9_illumina` | SRR24780875 (H7N9, duck; Illumina-Public-FluA) | 0.11 M pairs |
| `fluB_illumina` | SRR37298962 (influenza B) | 2.84 M pairs |
| `h5n1_nanopore` | SRR36760543 (H5N1) | 48,000 reads |

## Run

From the root of the data tree:

    BUILDS="flucut=$PWD/code/bin/flucut" \
    SETS="h5n1_illumina=illumina=datasets/public_runs/readsets/SRR39413549/SRR39413549_1.fastq.gz,datasets/public_runs/readsets/SRR39413549/SRR39413549_2.fastq.gz h7n9_illumina=illumina=datasets/public_runs/readsets/SRR24780875/SRR24780875_1.fastq.gz,datasets/public_runs/readsets/SRR24780875/SRR24780875_2.fastq.gz fluB_illumina=illumina=datasets/public_runs/readsets/SRR37298962/SRR37298962_1.fastq.gz,datasets/public_runs/readsets/SRR37298962/SRR37298962_2.fastq.gz h5n1_nanopore=nanopore=datasets/public_runs/readsets/SRR36760543/SRR36760543.fastq.gz" \
    CONFIGS="default=flucut=- markers_off=flucut=--markers,off" \
    code/benchmark/marker_cost/run.sh results/benchmarks/marker_cost

## Output

In the results directory: `times.tsv` (every timed run, with the load of
the machine), `inputs.tsv` (reads and bases of each data set) and `medians.tsv` (the median
wall seconds of each configuration on each data set, with the size of the
input and the megabases per second) and `machine.txt` (the processors used and the load at
the start).
