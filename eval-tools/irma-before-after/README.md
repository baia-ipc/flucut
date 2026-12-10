# irma-before-after

Compares IRMA's assembly of an influenza A amplicon sample before and
after flucut: IRMA on the reads as sequenced, and on the reads flucut
wrote. Each read is known by its classification from the mapping
([amplicon-classifier](../amplicon-classifier/README.md)), so the
comparison says which kinds of reads each run assembled, how deep each
run is along each segment, how far each consensus covers its segment,
and what changed in the consensus after flucut.

It also corrects a consensus: where reads with an internal deletion
outvote the 5' terminal reads at a column, the 5' terminal reads decide
([consensus correction](docs/correction.md)).

## Install

    mamba env create -f environment.yml
    conda activate irma-before-after

This environment runs all three packages (it adds samtools, pysam and
Biopython). The package imports `amplicon_classifier` from the directory
next to it, and `predictions_eval` for reading flucut's tags.

## Quick start

Classify the reads first, then compare the two IRMA runs:

    ../amplicon-classifier/amplicon-classifier -j 16 \
        -o classifier/sample1 sample1.fastq.gz
    ./irma-before-after compare -c classifier/sample1 -o irma/sample1 \
        -b irma_runs/sample1_IRMA -a irma_runs/sample1_flucut_IRMA

Open `irma/sample1/irma_report.html`.

Correct the consensus of the run after flucut:

    ./irma-before-after correct -c classifier/sample1 -o corrected \
        irma_runs/sample1_flucut_IRMA

The corrected run is written to
`corrected/sample1_flucut_IRMA_corrected/`, the IRMA run is not
changed.

## compare

| input | option | used for |
|---|---|---|
| output of amplicon-classifier | `-c` | the class of every read, the references (required) |
| IRMA run on the reads as sequenced | `-b` | the run before flucut |
| IRMA run on the reads flucut wrote | `-a` | the run after; repeat for several |

At least one run is needed; the consensus changes need both. A run is
labelled by its directory name without the sample name (`IRMA`,
`flucut_IRMA`); runs in directories of the same name (such as
`IRMA/raw/<set>/<barcode>` and `IRMA/flucut-default/<set>/<barcode>`)
by the first directory in which their paths differ (`raw`,
`flucut-default`).

| output | content |
|---|---|
| `irma_summary.json` | for each run (`runs`): its role, read counts by step, subtype, the reads assembled by class, the share assigned to the segment they map to, each consensus on its reference (length, bases covered, deletions, primers inside), the depth along each reference; and `consensus_changes`: each segment after against before |
| `irma_report.html` | the report ([reading it](docs/report.md)) |

predictions-eval reads `irma_summary.json` (`-i`) to show each run's
subtype next to flucut's.

## correct

See [consensus correction](docs/correction.md): when to use it, the
rule, the options (`--min-full`, `--dry-run`, `-f`) and the table of
changed and flagged columns.

## Tests

    python -m pytest tests
