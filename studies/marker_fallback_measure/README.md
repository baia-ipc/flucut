# Marker calls of several flucut builds against a truth

Does a change of flucut's marker reading call more markers correctly,
and does it call any wrongly? This evaluation runs several flucut builds
on the same samples and scores every marker call of each build against a
truth made without flucut's rules:

| datasets | truth |
|---|---|
| `inhouse_nanopore` (104 samples) | FluMut on the IRMA consensus: the residue at the position, and its truncation check for NS1-tail and PB1-F2; the cleavage-site script of Nextstrain for the cleavage site (`published_tools_comparison`) |
| `public_influenza_a`: the public influenza A runs of `public_illumina_a_runs`, `public_protocol_runs`, `public_runs_non_h5n1` and `public_h5nx_runs`, each run once | the same, on the IRMA consensus of the untrimmed reads (`processed/IRMA/raw/public_runs/<run>`) |
| `simulated_illumina_influenza_a`, `simulated_illumina_circulating_strains` | the genome the reads were simulated from (`marker_calls_vs_genome`) |

NA-stalk has no truth on the consensus datasets (no tool reads it): its
calls are listed, not scored. The influenza B samples of the public runs
(subtype B in their sample table) are scored apart, as
`public_influenza_b`: they carry none of these influenza A markers, so
every firm call on them is wrong (their cleavage site, monobasic in
influenza B, is left out).

## Run

```bash
code/studies/marker_fallback_measure/run.sh \
    results/studies/marker_fallback_measure \
    V0=builds/V0/bin/flucut V1=builds/V1/bin/flucut
```

Each build is named on the command line (`<name>=<flucut program>`).
`COMPARE="V0:V1"` names the pairs whose changed calls are listed (by
default each build against the one before it); `JOBS` and `THREADS` set
the flucut runs at a time and the threads of each (3 and 4); `STEPS`
chooses the steps.

| step | what it does |
|---|---|
| `datasets` | the sample tables of the consensus datasets, with the output folder of each build (`datasets/`) |
| `run` | every build on every sample, with the options of its sample sheet and the built-in references; only the summary and the log are kept (`runs/<build>/<dataset>/` through the run step of `reference_set_comparison`, `genome/<build>/<dataset>/` through `marker_calls_vs_genome`) |
| `tools` | `published_tools_comparison` on the calls of each build (`tools/<build>/<dataset>/`); FluMut, Nextclade and the script run once, for the first build, and the others share their readings |
| `anchors` | `flucut -D` of each build on the first 100 reads of one sample (`anchors_reads` in the settings): the references a marker is not read from (`results/anchors/<build>.log`) |
| `score` | the tables below |
| `timing` | the builds in turn on the samples of `timing` in `settings.yaml`, `ROUNDS` times (5); run it alone, on a quiet machine: `STEPS=timing run.sh ...`; `TIMING_NAME=<name>` writes `<name>.tsv` and `<name>_summary.tsv` instead, for another set of builds |

## Results (`results/`)

| file | content |
|---|---|
| `calls.tsv` | one row per build, dataset, sample and marker: the truth, flucut's value and verdict, and the class |
| `counts.tsv` | the classes per build, dataset and marker (`all`: every marker), for all samples and for those without a frameshift before the position (`no_frameshift`) |
| `changes.tsv` | every call that changes between the two builds of a pair, and how |
| `changes_summary.tsv` | the changes counted |
| `anchor_searches.tsv` | per build, dataset and marker: the reads searched for the marker |
| `records_without_anchor.tsv` | per build, every influenza A reference without the anchor of a marker: the samples that chose it for their segment and the classes of that marker's calls in them |
| `timings.tsv`, `timing_summary.tsv` | the wall time of every timed run; median, range and ratio per input and build, and the load average |

Classes: **TP** flucut's call is the value of the truth; **FP** it is
another value; **FN** the truth has a value and flucut no call; **TN**
neither has one; **no_truth** flucut calls and the truth has no value. A
call is a value with the verdict `firm` or `confirm`; a value with
another verdict (`too few reads`, `unresolved`) counts as no call, and
`not_firm` counts these values apart. A marker for which a build gives
no row is taken as not called. Changes: **gained** (FN to TP), **lost**
(TP to FN or FP), **new error** (FN or TN to FP), **corrected** (FP to TP);
other changes are named by their two classes.

As in `published_tools_comparison`, a disagreement often comes from a
frameshift in the consensus, not from the reads: compare the
`no_frameshift` rows.

Tests: `make test` in `code/studies`.
