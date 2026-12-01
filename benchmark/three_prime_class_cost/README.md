# Cost of the 3' internal-priming class

What it costs to classify the 3' end of each read (the category
`internal_3p`, and the probe of a Uni12-side primer facing the layout
at the right end, see `docs/manual/internal_priming.rst`), measured on
real reads with the production path: references, end classification,
markers, reports, all as in a default run.

## Setup

| | |
|---|---|
| builds | two builds of flucut, without and with the class, both `make` with the default flags, on the same machine |
| input | one Nanopore sample (a `fastq_pass` directory) |
| options | defaults (built-in references), `-j 4` |
| rounds | the two builds in alternation, several rounds; on a shared machine, note the load average during the runs and leave out the rounds that ran under a high load |

The command of each run (`<flucut>`: `bin/flucut` of one build):

    /usr/bin/time -f "%e\t%U\t%S\t%M" -o time.txt \
        <flucut> -j 4 -o out fastq_pass/barcode09

Both builds should do the same work: compare the number of records each
run writes (the reads split into amplicons and the flanks of the
deletion reads count as records).

## What it measures

The wall time, the CPU time (user + system) and the peak memory of each
build, over the rounds. The extra work of the class is the probe of the
facing primer, located only on the reads that carry one, and two more
coverage classes.
