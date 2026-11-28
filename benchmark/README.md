# Benchmark

The measurements of flucut on reads whose truth is known (simulated)
and on public sequencing runs, and the scripts that make them. Each
directory has a README with its scripts and how to run them; each
script gives its usage in its first lines.

| directory | what it holds |
|---|---|
| `simulation/` | the simulated reads: the genomes, `simulate.py` (amplicon reads with the origin of every base), `mix_reads.py` |
| `scoring/` | the measures: the trimmed reads against the truth (`score_reads.py`), the IRMA consensus against the true genome (`compare_consensus.py`), time and memory (`measure.py`) |
| `trimmers/` | flucut and the other primer trimmers on the same reads: every configuration (`trimmers.py`), the tools (`TOOLS.md`), a summary (`COMPARISON.md`) |
| `public_runs/` | flucut and the other trimmers on public sequencing runs: the codon of the internal priming site and the consensus |
| `reference_choice/` | how flucut chooses the reference of each segment, names the subtype of a sample and sees a second subtype, on simulated genomes at graded distances from the built-in references |

The results are not kept here: each script writes its tables where it
is told to, and the numbers quoted in the manual and the methods name
the script that measures them, so that they are measured again on the
build they describe.

## Quick start

The comparison of the trimmers on one set of simulated reads, with the
programs in the environment (see `trimmers/README.md`):

    benchmark/simulation/make-genome.sh genome
    python3 -I benchmark/simulation/simulate.py genome/genome.fasta sim
    benchmark/trimmers/run-tools.sh sim work

The scripts run with Python 3 and edlib (`python-edlib`), and numpy for
`reference_choice/`.
