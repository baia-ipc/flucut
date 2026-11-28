# The comparison of flucut with other primer trimmers

flucut and the other tools trim the same simulated reads
(`../simulation/`); the trimmed reads are scored against the truth of
every base and assembled by IRMA, and the consensus is compared with
the true genome (`../scoring/`). The measure which decides is the IRMA
consensus: whether a variant of the consensus comes from a primer, at
the segment ends or at an internal priming site. The reads lost and the
bases left or removed at the read ends come next; speed and memory
last.

The tools, and why each is configured as it is: `TOOLS.md`. A summary
by tool and the features no other tool has: `COMPARISON.md`. The
results: `../RESULTS.md`.

## The configurations

`trimmers.py` defines every configuration of every tool once: it writes
the shell script that trims the reads, so that the trimming scored, the
trimming timed and the command line printed in a table are the same
commands. The programs are called by their names (put them in the
`PATH`):

    python3 -I benchmark/trimmers/trimmers.py script cutadapt out/cutadapt \
        sim/reads.fastq.gz anchor=1 e=0.1 > cutadapt.sh
    bash cutadapt.sh            # writes out/cutadapt/trimmed.fastq.gz

The tools and their parameters are listed in its first lines;
`trimmers.py grid <tool>` lists the parameter sets tried when the tool
is tuned. The lines after `# command` in a script are its command
lines.

flucut is run in its configurations side by side, as its result
depends on the references: with its default options (the reads are
classified against the built-in references and the conserved termini
kept at the terminal ends), with `-r off` (no references: every primer
base removed; the primers of influenza A and B are then both searched)
and with `-r off --virus a` (the primers of influenza A alone).

## IRMA

IRMA 1.4.0 with IRMA-core 0.11.0, IRMA-viz 0.2.2 and LABEL 0.7.2: an
installed release, or one built from the sources by `setup-irma.sh`.
The module is `FLU-minion` (the configuration of IRMA for Nanopore
reads), as it is, and with the reference elongation on (`SKIP_E=0`),
which extends the consensus into the untranslated regions of the
segments.

## Running

    benchmark/simulation/make-genome.sh genome
    benchmark/trimmers/setup-irma.sh tools
    benchmark/trimmers/run-irma-checks.sh genome/genome.fasta work \
        bin/flucut tools/irma/IRMA

`run-irma-checks.sh` simulates the reads, trims them with flucut, runs
IRMA and compares each consensus with the truth.

The other scripts, each with its usage in its first lines; the
programs are given in the environment (`FLUCUT`, `IRMA`, `IRMA_CORE`,
`BBDUK`, `PORECHOP`, `DORADO`, `BARBELL`, `SAMTOOLS`, `MINIMAP2`;
cutadapt and a `python3` with edlib in the `PATH`), and a tool whose
program is not given is left out:

| script | what it does |
|---|---|
| `run-tools.sh <simulation> <outdir>` | every tool on one set of simulated reads: read-level scores, IRMA consensus with and without the elongation, the codon of the site |
| `run-coverage.sh <genome> <workdir> <flucut> <IRMA> <irma-core>` | 10, 20 and 40 reads per segment, three seeds each: flucut, cutadapt and the IRMA-core trimmer, IRMA majority consensus |
| `run-flucut-options.sh <simulation> <outdir>` | flucut alone, read-level scores by its options: references, adapter search, errors allowed in a primer |
| `run-speed.sh <simulation> <outdir> [<copies>]` | time and memory of every tool (`../scoring/measure.py`) on the reads repeated 10 times |

The reads of the other sets are simulated with the options of
`simulate.py`: `--barcodes 4` (native barcoding adapters outside the
primers), `--flank-max 0` (no random flanks), `--error-rate 0.01` to
`0.12`, `--joined-share 0.05`.

The comparison of the manuscript, with each comparator tuned, five
seeds, two genomes and the timings on one recorded machine, is run by
`trimmer_comparison/run.sh` of the project (outside this repository),
from `trimmers.py` and the scripts of `../simulation/` and
`../scoring/`.
