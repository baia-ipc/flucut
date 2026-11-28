# Scoring

The measures of the benchmark, on reads simulated by
`../simulation/simulate.py` (whose truth gives the origin of every
base) and on any command. Each script gives its usage in its first
lines.

## The trimmed reads: `score_reads.py`

    python3 -I benchmark/scoring/score_reads.py work/sim \
        work/flucut/reads.fastq.gz flucut

It finds each written read in its input read and counts the reads
written and lost (and the template bases of the reads lost), the
template bases removed from the reads written, the primer bases kept
(in all, and apart those of the primer tails and those of the
conserved termini, which flucut keeps on purpose at the terminal ends
when it has references), the flanking bases kept, the primer bases
kept at the internal priming site, and the reads split: flucut writes a
read which holds several amplicons as several reads, so it can write
more reads than it was given.

## The consensus: `compare_consensus.py`

    python3 -I benchmark/scoring/compare_consensus.py work/sim \
        work/irma/flucut flucut

It aligns the consensus of each segment of an IRMA run (the amended
consensus, or with `--plain` the majority consensus) to the true
segment, and counts the bases missing and those beyond each end, the
differences inside, the ambiguous bases and the Ns. It also reads the
codon of the internal priming site (`site_codon`: bases 5 to 7 of the
site, ATA in the template, AAA in the primer), whatever the genome.

## Time and memory: `measure.py`

    MEASURE_CPUS=28-31 python3 -I benchmark/scoring/measure.py flucut \
        "flucut -j 4 -o out reads.fastq.gz"

It reports the wall time, the CPU time and the peak memory of a
command; with `MEASURE_CPUS=<list>` in the environment the command is
confined to these processors (e.g. 4 cores of a larger machine). It
also reports how quiet the machine was: the load average when the
command started, and the CPU time other programs spent on the
processors of `MEASURE_CPUS` meanwhile (close to 0 when nothing
disturbed the measurement).
