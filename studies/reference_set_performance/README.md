# Reference set performance

flucut finds primers, the subtype and the markers with the help of
reference sequences: a large built-in set, or the 31 sequences of the seed
panel of IRMA (`-r references/irma_seed_panel/irma-flu-references.fasta`).
`reference_set_comparison` counts what changes between the two sets. This
evaluation says which set is right: it runs flucut with each set and scores
the result against a truth, as TP, FP, FN, TPR, FPR and precision.

| what is scored | truth | datasets |
|---|---|---|
| the origin of each read end (terminal, internal priming, none) | the mapping check (`eval-tools/amplicon-classifier`, minimap2), as in `read_classification_vs_mapping` | `inhouse_nanopore` (104 samples) |
| the subtype of the HA and the NA, and the reference chosen for each segment | the genome that was simulated; the subtype of the sample sheet; the subtype IRMA names for the consensus of a public run | all |
| the markers (PB2-627, PB2-701, PA-38, NA-275, HA-226-228, M2-31, NA-stalk, NS1-tail, PB1-F2) | the genome, read by `marker_calls_vs_genome/scripts/genome_truth.py`; for the in-house samples the residues FluMut reads in the IRMA consensus (`published_tools_comparison`) | all |

The datasets are `inhouse_nanopore`, `simulated_illumina_influenza_a`,
`simulated_error_rates`, `simulated_primer_schemes` (reads of one simulated
genome: HA H5, NA N1), `public_illumina_a_runs` and
`public_nanopore_a_runs`. The truth of a public run is the IRMA consensus of
the same reads: two ways of reading one sample, not a truth. The sets are in
`settings.yaml`; a set can be added there (the first is the one the others
are compared with).

## Run

One dataset at a time, then the datasets together:

```bash
code/studies/reference_set_performance/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/reference_set_performance/inhouse_nanopore

code/studies/reference_set_performance/combine.sh \
    results/studies/reference_set_performance
```

`FLUCUT` is the flucut program (default: `bin/flucut`), `THREADS` the
threads of each run and `JOBS` the samples run at once. A run that has
finished is not repeated, so an interrupted run can be started again. To
share one output between two machines, start `run.sh run` on the second
with `REVERSE=1` (the samples in reverse order; a sample another run is
working on is left to it). The trimmed reads kept for `ends` take about
600 MB for each sample of `inhouse_nanopore` (60 GB with both sets).

| step | what it does |
|---|---|
| `run` | flucut on every sample with each set, in `work/flucut/<set>/<sample>/`; for a dataset with mapping tables the trimmed reads are kept (they carry the origin flucut gives each end), else only the summary and the log |
| `truth` | `work/expected_subtype.tsv` and `work/expected_markers.tsv` |
| `subtype` | `results/subtype_calls.tsv`, `reference_calls.tsv`, `subtype_summary.tsv` |
| `markers` | `results/marker_calls.tsv`, `marker_summary.tsv`, `marker_differences.tsv` |
| `ends` | only with `classifier_dir`: `results/ends/` (below); the slow step |

`combine.sh` pools the datasets by group (`groups.yaml`: in-house,
simulated, public Illumina, public Nanopore) into `pooled/`.

## What the dataset must give

`sample` and `reads_1` (and `reads_2`, `platform`, `flucut_options`, as for
`reference_set_comparison`), and for the truth either `genome_path` with
`expected_subtype_ha` and `expected_subtype_na`, or `truth` (a folder with
`genome.fasta`), or a table of FluMut readings named in `settings.yaml`
(`marker_truth_tables`) and a `subtype` column. For `ends`: `classifier_dir`
and, for the intervals, `run`.

## How a call is scored

- **Read ends.** For each end of each amplicon, the call of flucut and the
  call of the mapping are paired as in `read_classification_vs_mapping`
  (`scripts/end_calls.py` of that evaluation is run on the reads of each
  set). Over the ends the mapping classifies, a class c (terminal, internal)
  has TP (both call c), FP (flucut calls c, the mapping another class), FN
  (the mapping calls c, flucut another call, *not located* included) and TN;
  TPR = TP / (TP + FN), FPR = FP / (FP + TN), precision = TP / (TP + FP).
  The ends the mapping leaves undetermined are in no score. The ends flucut
  does not locate are counted as a share of the paired ends and of the ends
  the mapping classifies and of all ends, reads that do not map included
  (`end_not_located.tsv`); `end_reported.tsv` gives the ends the summaries
  report unknown, of the ends with a primer. The intervals resample the
  sequencing runs. `end_differences.tsv` counts, for the ends the two sets call
  differently, whether the mapping agrees with the first set, the other
  set, neither, or leaves the end undetermined.
- **Subtype.** For each sample, the HA and the NA subtype flucut names is
  `correct`, `wrong` or `not located` (it names none).
- **Chosen reference.** For each segment, the reference flucut chose is a
  record of the right segment or not; for the HA and the NA its subtype
  (from its header or its name) is the truth or not, or unknown.
- **Markers.** A marker is reported when its verdict is `firm` or
  `confirm`. TP: the value reported is the truth; FP: another value; FN: the
  truth has a value and none is reported. A truth without a value (the
  anchor is not in the genome; FluMut cannot read the position) is not
  scored. From the IRMA consensus of the in-house samples the truth is
  scored apart where FluMut warns that the consensus is shifted before the
  position (`subset`: `all`, `no_frameshift`, `frameshift`). Pooled rows
  (`all`) cover the six markers FluMut reads (PB2-627, PB2-701, PA-38,
  NA-275, HA-226-228, M2-31), so that every dataset is pooled over the
  same markers; NA-stalk, NS1-tail, PB1-F2 and the cleavage site have rows
  of their own (the first and PB1-F2 are not called from reads of at most
  151 bases). The share read correctly is TP / (TP + FP + FN).
  `marker_differences.tsv` lists the samples where the sets report different
  values, with the truth and which set is right.

## Results

`results/` of each dataset output: the tables above, `flucut_build.tsv`
(version and checksum of the program). `pooled/` of the study folder, from
`combine.sh`:

| file | content |
|---|---|
| `subtype_by_group.tsv` | per group and set: subtypes correct, wrong, not located; references of the right segment and subtype |
| `marker_by_group.tsv` | per group, set, marker and subset: TP, FP, FN, share read correctly, precision |
| `marker_differences_by_group.tsv`, `marker_differences.tsv` | the values the sets report differently, by group and marker, and the samples |

`results/ends/` of `inhouse_nanopore`: `end_scores.tsv`,
`end_not_located.tsv`, `end_reported.tsv`, `end_differences.tsv`
(and its counts, `end_differences_<first>_<other>.tsv.gz`),
`flucut_references.tsv`, and for each set `<set>/end_calls/` (counts of the
ends of each sample). A folder `<set>/end_calls/` that is complete is not
written again.

## Scripts

| script | role |
|---|---|
| `scripts/run_sample.sh` | flucut on one sample with each set |
| `scripts/make_truth.py` | the truth of each sample |
| `scripts/calls.py`, `scripts/runs.py` | what a flucut summary says; the runs of a dataset |
| `scripts/score.py` | rates and the outcome of one subtype or marker call |
| `scripts/subtype_tables.py`, `scripts/marker_tables.py`, `scripts/set_differences.py` | the subtype, reference and marker tables |
| `scripts/end_tables.py`, `scripts/end_scores.py`, `scripts/end_differences.py` | the read ends: run, scores, ends the sets call differently |
| `scripts/combine.py` | the datasets pooled by group |

Tests: `make test` in `code/studies`.
