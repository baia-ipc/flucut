# sample-runner

Runs flucut, IRMA before and after flucut and the evaluation packages
over the samples of a dataset file, and collects the per-sample outputs
into tables. For each sample it joins the raw reads, runs flucut, IRMA
on the raw reads and on the reads flucut wrote,
[amplicon-classifier](../amplicon-classifier/README.md),
[irma-before-after](../irma-before-after/README.md) `compare` and
[predictions-eval](../predictions-eval/README.md), reads one codon in
both IRMA runs, and compares their consensus over the whole genome.

A step whose finished output exists is not run again: a run resumes
where it left off, a failed sample does not stop the others, and
runners on several machines can share the samples of one output
directory.

## Install

    mamba env create -f environment.yml
    conda activate sample-runner

This provides minimap2, samtools and the Python packages. flucut and
IRMA are not part of it: IRMA is named in the dataset file. flucut is the
one built from this repository (`make`, giving `bin/flucut`) unless the
dataset file names another program.
The environment of the evaluations (`code/studies`, `make env`) runs
it too.

## Quick start

A dataset file names the samples, the programs and the settings
([docs/dataset.md](docs/dataset.md)):

    # dataset.yaml
    name: my_runs
    samples: samples.tsv        # sample, reads_source, reads_1
    tools:
      irma: /opt/irma/IRMA

Process every sample, then collect the tables:

    ./sample-runner run -v --jobs 4 dataset.yaml out
    ./sample-runner collect dataset.yaml out

`out/<sample>/` then holds every output of a sample and `out/tables/`
the tables over the samples ([docs/outputs.md](docs/outputs.md)). List
the steps still to do without running anything:

    ./sample-runner run -n dataset.yaml out

## Commands

| command | what it does |
|---|---|
| `run [--jobs n] [--only a,b] dataset.yaml out` | processes the samples (all, or some), `--jobs` at a time |
| `run --steps raw_reads,flucut --no-nice --jobs 1 dataset.yaml out` | only those steps of each sample (the raw reads are kept for the others), at normal priority: the timing of flucut on every sample, read from `logs/<sample>/flucut.log` |
| `run --steps raw_reads,references,alignments --jobs 4 dataset.yaml out` | only the kept alignments of each sample (and the references they were made with), to classify later without mapping again |
| `run --on host1,host2 dataset.yaml out` | starts a runner in the background on each host (ssh); they share the samples, so `out` must be on a file system all of them see; every host is tried, the ones where ssh failed are listed and the exit status is not zero. With `-n`, only prints the command each host would run |
| `stop [--on hosts] dataset.yaml out` | stops the runners of this machine (or of the hosts); the steps they were running finish, and the next runner continues those samples |
| `collect dataset.yaml out` | the tables over the samples, in `out/tables/` |
| `run --steps flucut_<arm>,irma_<arm>,consensus_<arm> dataset.yaml out` | only the steps of an arm of the dataset file ([docs/dataset.md](docs/dataset.md)): flucut with other options, IRMA on its reads, the comparison with IRMA on the raw reads |
| `site`, `consensus` | one step of one sample, as `run` makes it |

The runner works at the lowest priority (`nice` 19): machines may be
shared. Its messages go to `out/logs/runner_<time>_<host>.log`, each
step's to `out/logs/<sample>/<step>.log` with the time and memory GNU
time measured.

## Documentation

- [The dataset file](docs/dataset.md): the samples table, the programs,
  every setting, with the dataset of the I351K validation as example.
- [Steps and outputs](docs/outputs.md): what each step runs, when it is
  done, where it writes, and the collected tables.

## Tests

    python -m pytest -q tests

They need neither flucut nor IRMA nor reads.
