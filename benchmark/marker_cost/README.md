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

## Results (median wall seconds)

| data set | unplaced searched | `--markers off` | unlocated-skip | seed filter |
|---|---:|---:|---:|---:|
| H5N1 Illumina | 16.19 | 13.02 | 13.82 | 17.77 |
| H6N6 Illumina | 7.11 | 5.68 | 5.79 | 7.66 |
| influenza B Illumina | 181.8 | 180.4 | 180.9 | |
| H5N1 Nanopore | 2.71 | 2.60 | | 2.77 |

The default, `--markers off` and seed-filter columns are 5 rounds; the
unlocated-skip column and the influenza B row are 3 rounds. The runs
inside a round agree within 0.1 s.

Filtered reads: with `--unplaced filter` on H5N1 Illumina, 16.47 s before
and 13.49 s after the filtered reads stopped being searched.

Marker observations lost when unlocated reads are not searched (value
reads summed over the nine markers): H5N1 92,587 to 92,581 (6 reads); H6N6
6 to 0; influenza B 0 to 0 (the nine markers are influenza A markers);
Nanopore unchanged. No marker verdict changes.
