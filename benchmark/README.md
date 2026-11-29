# Benchmark

The measurements of flucut on reads whose truth is known (simulated)
and on public sequencing runs, and the scripts that make them. Each
directory has a README with its scripts and how to run them; each
script gives its usage in its first lines.

| directory | what it holds |
|---|---|
| `scoring/` | time and memory of a command (`measure.py`) |
| `run_time/` | time and peak memory of each processing step of a set of samples, from the GNU time logs the processing wrote (`run_times.py`) |
| `trimmers/` | flucut and the other primer trimmers on the same simulated reads, tuned, over several seeds, genomes and kinds of reads, with IRMA and the timings: `run.sh <dataset> <output>` (`README.md`), every configuration (`trimmers.py`), the tools (`TOOLS.md`) |
| `public_runs/` | flucut and the other trimmers on public sequencing runs: the codon of the internal priming site and the consensus |
| `reference_choice/` | how flucut chooses the reference of each segment and names the subtype of a sample, on simulated genomes at graded distances from the built-in references |
| `three_prime_class_cost/` | the time the classification of the 3' end of the reads costs, measured on real reads (a note: the setup, the commands and the result) |
| `marker_cost/` | what the marker search costs on Illumina and Nanopore, with and without it, and what skipping it in some reads would save (the script, the setup and the results) |

The results are not kept here: each script writes its tables where it
is told to, and the numbers quoted in the manual and the methods name
the script that measures them, so that they are measured again on the
build they describe.

## Quick start

Simulated reads of one genome, and flucut scored on them
(with [read-simulation](../eval-tools/read-simulation/README.md), in
`eval-tools/`, which holds the simulator and the scorers of results):

    eval-tools/read-simulation/make-genome.sh genome
    eval-tools/read-simulation/read-simulation simulate genome/genome.fasta sim
    bin/flucut -o trimmed sim/reads.fastq.gz
    eval-tools/read-simulation/read-simulation score-reads sim \
        trimmed/reads.fastq.gz flucut

The comparison with the other trimmers, from a dataset file:
`trimmers/README.md`.

The scripts run with Python 3 and edlib (`python-edlib`), and numpy for
`reference_choice/`.
