# Cost of the 3' internal-priming class

What it costs to classify the 3' end of each read (the category
`internal_3p`, and the probe of a Uni12-side primer facing the layout
at the right end, see `docs/manual/internal_priming.rst`), measured on
real reads with the production path: references, end classification,
markers, reports, all as in a default run.

## Setup

| | |
|---|---|
| builds | `492d92c2` (without the class) and `25e26844` (with it), both `make` with the default flags, gcc 13.3.0, on the same machine |
| input | one in-house sample, Nanopore R10, `20250813_Influenza_Run_33_R10/barcode09` (`fastq_pass` directory, 410,480 reads) |
| options | defaults (built-in references), `-j 4` |
| rounds | the two builds in alternation, 8 rounds; the machine was shared (load average 10 to 44 during the runs) |

The command of each run (`<flucut>`: `bin/flucut` of one build):

    /usr/bin/time -f "%e\t%U\t%S\t%M" -o time.txt \
        <flucut> -j 4 -o out fastq_pass/barcode09

Both builds did the same work: every run wrote 485,817 records from the
410,480 reads (the reads split into amplicons and the flanks of the
deletion reads counted as records).

## Result

Rounds 3 to 7 (round 1 ran at load 44, round 2 of the first build and
round 8 of both failed for lack of disk space and have no times):

| round | wall s, without | wall s, with | CPU s (user + system), without | CPU s, with |
|---|---:|---:|---:|---:|
| 3 | 19.40 | 19.49 | 64.07 | 64.20 |
| 4 | 18.75 | 19.04 | 62.48 | 63.09 |
| 5 | 18.98 | 19.05 | 62.74 | 63.60 |
| 6 | 19.10 | 19.34 | 62.95 | 63.73 |
| 7 | 18.67 | 19.18 | 62.12 | 63.73 |
| median | 18.98 | 19.18 | 62.74 | 63.60 |

The class costs about 1% of the time (median wall +1.1%, CPU +1.4%;
every round goes the same way, by 0.1 to 1.6 s of CPU). The extra work
is the probe of the facing primer, located only on the reads that carry
one (5,395 of the 410,480 reads here), and two more coverage classes.
The peak memory grows from 64.4 to 67.0 MB.
