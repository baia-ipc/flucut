# What the marker reading costs

Wall-clock time of flucut with and without the amino-acid marker search,
on Illumina and Nanopore reads, and what skipping the search in some
reads would save. `run.sh` times every configuration on every data set;
its first lines say how to call it.

## Setup

One machine (2 x Xeon Gold 6154), four processors chosen as the quietest
of a NUMA node (`taskset`, `-j 4`), inputs and outputs in `/dev/shm`,
one warm-up run, then rounds in an order turned by one place per round.
The three builds differ only in the marker path:

| build | marker search |
|---|---|
| unplaced searched | located reads: markers of their segment; unplaced Illumina fragments: all nine markers, both orientations |
| located only (the default) | as above, but a read placed on no segment is not searched |
| seed filter | unplaced searched, plus a test before each anchor alignment that rules out a read which holds none of the e+1 pieces of the anchor (a pigeonhole argument, lossless) |

Data sets: SRR39413549 (H5N1, Illumina, 1.23 M reads), SRR27468970
(H6N6, Illumina, a divergent strain), SRR37298962 (influenza B,
Illumina), SRR36760543 (H5N1, Nanopore).

## Results

The median wall seconds of each configuration and data set, over the
rounds, are written to `results/benchmarks/marker_cost/medians.tsv` (every run in
`times.tsv`, the machine in `machine.txt`).
