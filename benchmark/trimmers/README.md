# flucut and other primer trimmers on the same reads

flucut and the other primer and adapter trimmers trim the same simulated
reads, whose origin is known for every base (`read-simulation`, in `eval-tools/`); the
trimmed reads are scored against that truth and assembled by IRMA, and
the consensus is compared with the true genome (`read-simulation score-consensus`). The
measure which decides is the IRMA consensus: whether a base of the
consensus comes from a primer, at the segment ends or at the internal
priming site. The reads lost and the bases left or removed at the read
ends come next; time and memory last.

The comparison is made to be fair:

- **every comparator tuned** on reads of its own (a seed not used in the
  comparison), with a measure declared in advance, in anchored and in
  windowed forms where the tool has them; flucut runs with its defaults;
- **several seeds** for every set of reads, reported as median and range;
- **several genomes** and **three kinds of reads** (random flanks at the
  read ends, native barcoding adapters, no flanks);
- **every timing on one recorded machine**, each command confined to the
  quietest processors, with the quietness measured for each timing.

The tools, and why each is configured as it is: [TOOLS.md](TOOLS.md).

## Quick start

    cd code/studies && make env && cd ../..     # the Python of the scripts
    code/benchmark/trimmers/run.sh              # lists the steps
    code/benchmark/trimmers/run.sh \
        code/datasets/simulated_far_near_genomes/dataset.yaml \
        results/benchmarks/trimmers/simulated_far_near_genomes
    code/benchmark/trimmers/run.sh \
        code/datasets/simulated_far_near_genomes/dataset.yaml \
        results/benchmarks/trimmers/simulated_far_near_genomes timings compression \
        tables manuscript versions        # alone, on a quiet machine

`run.sh` takes a dataset file and an output directory, like the
evaluations of `code/studies` (see its README: the output directory, its
`run_info/`, `--settings`, `FLUCUT`, `STUDIES_PYTHON`, `JOBS`). Without
steps it runs every step but `timings` and `compression`, which measure
time and must run alone. A step run again redoes its work, except the
simulations and the trimmings whose commands have not changed, and the
IRMA runs older than their trimmed reads. Every table is written sorted,
so that two runs give the same tables.

The trimmers are those of the conda environment of `envs/trimmers.yml`
(`run.sh env` creates it at `.conda/trimmers` beside the repository, or
at `TRIMMERS_ENV`). IRMA, its IRMA-core and dorado are not conda packages:
the dataset names them (`tools:`). IRMA 1.4.0 can be installed from its
sources with `scripts/install-irma.sh`.

## The dataset

A dataset gives the sets of reads to simulate, one per row of its
`samples.tsv`:

| column | meaning |
|---|---|
| `sample` | the name of the set of reads (e.g. `near_flanks`) |
| `genome`, `genome_path` | the label and the FASTA of the genome (segments end to end, with the conserved termini, as `read-simulation simulate` needs) |
| `kind` | `flanks` (read-simulation simulate's default: 0-40 random bases at each read end), `barcoded` (native barcoding adapters, then the random bases) or `plain` (no flanks: the reads begin with the primer) |
| `simulate_options` | the options of `read-simulation simulate` that make this kind (`--barcodes 4`, `--flank-max 0`) |

and, under `resources: genomes:`, a table of the genomes (`label`,
`source`, `caption`: the words naming it in the table captions), and
under `tools:` the programs `irma`, `irma_core` and `dorado`.
`datasets/simulated_far_near_genomes` is such a dataset.

## The settings

`settings.yaml` gives what is compared and how often: the configurations
(`configs.tsv`), the build of flucut (`flucut_commit`, or `FLUCUT`), the
seeds and the tuning seed, the set of the main table, the error series,
the sets and configurations of `irma_modes` and `coverage`, the timings
(sets, copies of the reads, threads, rounds), the release of flucut the
manuscript tables name (`manuscript: flucut_release`; empty: the version
flucut gave), and the words by which the manuscript tables name each
other. Give another file with `--settings`.

`configs.tsv` lists every configuration: its tool (a family of
`trimmers.py`), its parameters or `tuned`, the kinds of reads it runs on,
and whether it is given the true genome (an upper bound: iVar and
samtools ampliconclip map the reads to it, which a real sample never
offers). `trimmers.py` writes the commands of a configuration as a shell
script, so that the trimming scored, the trimming timed and the command
printed in a table are the same:

    python3 -I code/benchmark/trimmers/trimmers.py script cutadapt out \
        sim/reads.fastq.gz --params "anchor=1 e=0.1" > cutadapt.sh
    bash cutadapt.sh            # writes out/trimmed.fastq.gz

`trimmers.py grid <tool>` lists the parameter sets tried when a tool is
tuned. flucut runs side by side in several configurations, as its result
depends on the references: its defaults, `-r off --virus a` (every
primer base removed) and the true genome as references.

## The tuning

For each tool with parameters, every parameter set of its grid trims the
reads of the tuning seed of every set and is scored against the truth.
The set chosen for a kind of reads is the one with the fewest
**misplaced bases**, summed over the genomes: template bases removed
(from the reads written, and those of the reads not written) plus
primer, flank and internal-site bases kept, each counted once
(`scripts/choose_tuned.py`). Every table names the parameters chosen
(`results/tuning/chosen.tsv`); the scores of every set tried are in
`results/tuning/scores.tsv`.

## The steps

| step | what it writes |
|---|---|
| `env`, `bin` | the environment; `work/bin/`: flucut and its commit, launchers of IRMA (low priority, `NSLOTS` cores, working files in `IRMA_TMP` or `/dev/shm`), IRMA-core and dorado |
| `genomes` | `results/genome_identity.tsv`: each segment against its closest built-in reference of flucut |
| `simulate` | `work/sim/<set>/seed<N>/`: the reads and their truth; `work/sim/errors/`: the error series |
| `tune` | `work/tuning/`, `results/tuning/` |
| `trim`, `score` | `work/trim/<set>/seed<N>/<config>.sh` (the commands), `<config>/` (the trimmed reads), `results/reads.tsv` |
| `consensus` | `work/irma/<set>/seed<N>/<config>/` (IRMA FLU-minion with the reference elongation, `envs/irma_elongation.sh`), `results/consensus.tsv` |
| `flucut` | `results/flucut_choices.tsv`: the scheme, platform and error allowance flucut chose in each run; `results/platform_check.tsv`: its reads with `-p nanopore` against its default |
| `errors` | `results/error_rates.tsv`: the error configurations at several mean error rates |
| `irma_modes` | `results/irma_modes.tsv`: IRMA as it is against IRMA with the elongation, on the reads of a few configurations (the tags in the read titles, the ends of the consensus) |
| `coverage` | `results/coverage.tsv`: IRMA as it is at a few reads per segment |
| `timings` | `results/timings/`: `machine.tsv` (the machine, the processors chosen, the load), `measurements.tsv` (every measurement, disturbed or not), `scripts/` (the commands timed) |
| `compression` | `results/compression.tsv`: flucut by `--compress-level` and threads, timed as the trimmers |
| `tables` | `results/reads_summary.tsv`, `consensus_summary.tsv`, `error_summary.tsv`, `timings_summary.tsv`: median and range over the seeds (`scripts/summarise.py` defines each measure) |
| `manuscript` | `results/manuscript/trimmers.tex` (every configuration on the main set), `trimmer_commands.tex` (the commands as run, the parameters chosen, the versions), `trimmers_all.tex` (every set, and the error series) |
| `versions` | `results/versions.tsv`: the programs and their versions, the genomes, the seeds |
| `reuse` | not run by default: copies from an earlier output directory (`REUSE_FROM=<dir>`) what does not depend on flucut, keeping its times: the simulations, the tuning, and the trimmings and IRMA runs of the untrimmed reads and the other tools. `trim` and `consensus` then redo only flucut's configurations (the other tools' scripts are compared without the line naming flucut's build). The copied paths are listed in `results/reused.tsv`. Example: `REUSE_FROM=old/ run.sh dataset.yaml new/ reuse env bin genomes simulate tune trim score consensus` |

The timings: for each timed set, the reads of seed 1 repeated several
times (the read names made unique) are trimmed by every configuration in
a memory file system (`MEMORY_DIR`, default `/dev/shm`). The processors
are the quietest of one NUMA node, chosen over 30 seconds
(`scripts/quiet_cpus.py`), and every command is confined to them; before
each round the script waits until they are idle, and a measurement
during which other programs used more than 5 % of them is marked
disturbed and repeated (`scripts/timings.sh`). Each configuration is run
once unrecorded, then in several rounds, in an order turned by one place
every round.

## Tests

`make test` in `code/studies` runs `tests/` with the tests of the
evaluations.
