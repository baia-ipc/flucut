# Benchmark

The measurements of flucut on reads whose truth is known (simulated)
and on public sequencing runs, and the scripts that make them. Each
directory has a README with its scripts and how to run them; each
script gives its usage in its first lines.

| directory | what it holds |
|---|---|
| `simulation/` | the simulated reads: the genomes, `simulate.py` (amplicon reads with the origin of every base), `mix_reads.py` |
| `scoring/` | the measures: the trimmed reads against the truth (`score_reads.py`), the IRMA consensus against the true genome (`compare_consensus.py`), time and memory (`measure.py`) |
| `trimmers/` | flucut and the other primer trimmers on the same simulated reads, tuned, over several seeds, genomes and kinds of reads, with IRMA and the timings: `run.sh <dataset> <output>` (`README.md`), every configuration (`trimmers.py`), the tools (`TOOLS.md`) |
| `public_runs/` | flucut and the other trimmers on public sequencing runs: the codon of the internal priming site and the consensus |
| `reference_choice/` | how flucut chooses the reference of each segment and names the subtype of a sample, on simulated genomes at graded distances from the built-in references |
| `three_prime_class_cost/` | the time the classification of the 3' end of the reads costs, measured on real reads (a note: the setup, the commands and the result) |

The results are not kept here: each script writes its tables where it
is told to, and the numbers quoted in the manual and the methods name
the script that measures them, so that they are measured again on the
build they describe.

## Quick start

Simulated reads of one genome, and flucut scored on them:

    benchmark/simulation/make-genome.sh genome
    python3 -I benchmark/simulation/simulate.py genome/genome.fasta sim
    bin/flucut -o trimmed sim/reads.fastq.gz
    python3 -I benchmark/scoring/score_reads.py sim \
        trimmed/reads.fastq.gz flucut

The comparison with the other trimmers, from a dataset file:
`trimmers/README.md`.

The scripts run with Python 3 and edlib (`python-edlib`), and numpy for
`reference_choice/`.
