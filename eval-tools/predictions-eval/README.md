# predictions-eval

Compares what flucut predicted for an influenza A amplicon sample with
the classification of the same reads from their mapping
([amplicon-classifier](../amplicon-classifier/README.md)), and flucut's
subtype with the one IRMA assembled.

flucut decides each read from short probes, without mapping. Read by
read, from the tags of the reads it wrote, this package checks the
origin and the position of each end, the bases removed, the class of
each read and the number of amplicons in a read. For the sample, from
flucut's summary, it checks the coverage by read origin, the complete
amplicons, the state of each segment and the subtype. Each check has a
share, what it is a share of, and limits that give its state (✓ ! ✕).

## Install

    mamba env create -f environment.yml
    conda activate predictions-eval

The package imports `amplicon_classifier` from the directory next to it.

## Quick start

Classify the reads first, then compare:

    ../amplicon-classifier/amplicon-classifier -j 16 \
        -o classifier/sample1 sample1.fastq.gz
    ./predictions-eval -c classifier/sample1 -o predictions/sample1 \
        -f trimmed/sample1.fastq.gz -s trimmed/flucut_summary.json

Open `predictions/sample1/predictions_report.html`. It begins with the
verdicts (is flucut's subtype the one the mapping shows? which checks
are outside their limits?). The comparison takes seconds: the reads are
not mapped again.

For several samples, one table with links to their reports:

    ./predictions-eval-overview -o predictions predictions/*/

## Inputs

| input | option | used for |
|---|---|---|
| output of amplicon-classifier | `-c` | the classification of every read (required) |
| reads written by flucut | `-f` | flucut's call for each read (its tags); default: the reads classified, if flucut wrote them |
| `flucut_summary.json` | `-s` | flucut's counts, amplicon lengths, coverage by read origin, segment states and subtype |
| group of the sample in the summary | `-g` | default: the group named as the sample |
| flucut's reference set | `-r` | default: the set the classifier chose from |
| output of irma-before-after | `-i` | the subtype of each IRMA run, next to flucut's |

At least one of `-f` and `-s` is needed.

## Outputs

| file | content |
|---|---|
| `predictions_summary.json` | the comparison: read by read (`flucut`; its `origin_3p_by_primer` and `scores_3p_by_primer` split the 3′ ends by the mapping's primer, `primer_both_internal` gives the primers of the ends both call internal, `category_by_right_primer` splits the class table by the primer flucut found at the 3′ end), flucut's reads at each measured site (`site_reads`), its complete amplicons, its coverage and the agreement of the depth (`coverage`), the subtype (`subtype`) |
| `predictions_report.html` | the report; it links to the classifier's report |

`predictions-eval-overview` writes `overview.html` and `overview.tsv`
(one line per sample) and, with `--segment HA`, `coverage_HA.html`.

## Documentation

- [Reading the report](docs/report.md): the verdicts, every check and
  its limits, the overview.
- [How it works](docs/method.md): how flucut's tags and summary are
  compared with the mapping, and the limits.

## Tests

    python -m pytest tests
