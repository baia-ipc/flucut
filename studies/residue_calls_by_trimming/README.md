# Residue calls by trimming

A primer that anneals inside a gene writes its own bases into the reads
that start there, so the IRMA consensus of untrimmed reads can carry the
primer's residue instead of the template's. This evaluation reports, for
every sample of a dataset, what IRMA calls at one such residue without
and with flucut, and judges each sample by a fixed set of outcomes
(fixed, still wrong, unchanged correct, broken, ...), by the sample's
group: *artefact* samples (the sample sheet reads the primer's residue)
and *controls* (it reads the template's). Beside the calls the report
holds:

- flucut's read classes, the coverage of the gene (measured by the
  classifier's mapping, predicted by flucut, and by each IRMA run) and the
  subtype of each sample, from three sources (sheet, flucut, IRMA);
- the genome-wide comparison of the two consensus sequences, collected
  from the whole-genome step of sample-runner: the positions that
  differ over all eight segments, and flucut's markers among them;
- the time each processing step took.

Nothing is run: the evaluation reads the outputs of the samples'
processing (`eval-tools/sample-runner`) that the dataset names. About
half a minute for 104 samples.

Overlap with other evaluations: [`priming_site_codon`](../priming_site_codon/README.md)
also reads one primed codon in the consensus before and after trimming,
but maps the reads itself, counts the codon by read class and judges no
outcome; the genome-wide section covers the ground of
[`trimmed_consensus`](../trimmed_consensus/README.md) and
[`consensus_changes_by_trimming`](../consensus_changes_by_trimming/README.md)
with the tables sample-runner writes.

## Run

```bash
code/studies/residue_calls_by_trimming/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/residue_calls_by_trimming/inhouse_nanopore
```

| step | what it does |
|---|---|
| `collect` | `results/summary/`: the calls, the outcomes, the read classes, the coverage, the subtypes, the step times and the genome-wide tables of all samples |
| `report` | `results/report/flucut_report.html` with `figures/` (PDF and PNG) and `tables/` |
| `bundle` | `results/report/flucut_report.zip`: the report and the run reports it links to, in one folder whose links work wherever it is unpacked |

## What the dataset must give

`samples.tsv`, one row per sample:

| column | |
|---|---|
| `sample` | `<run>/<barcode>`, also the folders of the sample's logs |
| `run`, `barcode`, `host`, `selection`, `reads_source`, `reads_1` | the sample and its reads (`reads_source` names how they were demultiplexed) |
| `role` | `artefact` or `control`: the group of the sample, which the outcomes depend on |
| `flucut_dir` | flucut's output: `flucut_summary.json` (and `flucut_build.json`, where the methods show the build) |
| `classifier_dir`, `predictions_dir` | the classifier's `classifier_summary.json`, and `predictions_summary.json` (merged with the classifier's by `predictions_eval.summary.merge`) |
| `irma_comparison_dir` | `irma_summary.json`, the depths of the two IRMA runs |
| `site_dir`, `consensus_dir` | sample-runner's site table, `<gene>_site.tsv`, and the whole-genome tables of the consensus (`segments.tsv`, ...) |
| `irma_dir`, `irma_untrimmed_dir`, `log_dir` | IRMA on the trimmed and on the raw reads, and the logs (`<step>.log` with GNU time) |

A sample with a step missing is left out and named in the log of the step.

`dataset.yaml`:

| key | |
|---|---|
| `resources.sample_sheet_manifest` | the sheet's rows, one per isolate: `sample_id`, `isolate`, `host`, `in_old_analysis`, `notes`, `selected`, `selection`, `run_dir` |
| `resources.sample_sheet_skipped` | the rows not analysed, with `reason` |
| `resources.classifier_reference_panel` | the references of the classifier's mapping, to place the residue on each sample's reference |
| `resources.run_reports` | optional: the folder with the combined flucut reports of the runs, `<run>/flucut_batch/flucut_report.html` and `flucut_dashboard.html` |
| `pipeline.site` | the residue read (as sample-runner reads it): `gene`, `residue`, `motif`, `codons` and `primed_codon`, `record` |
| `processed_with.flucut_commit` | optional: the flucut commit of the outputs; the methods show the build from `flucut/flucut_build.json` of the first sample when it exists |
| `pipeline.markers_commit` | optional: the commit of this repository whose `metadata/markers.yaml` the genome-wide section uses (default `HEAD`) |

## Settings

`settings.yaml` gives the thresholds of the outcomes (below), the
remarks added to doubtful samples, the protein pattern that places the
residue on a reference, the words of the manifest's `selection` and the
title of the report. The residues are those of the two codons of
`pipeline.site`: the primed codon's, and the other's, which the template
carries.

## The outcomes

The call is the amino acid of the codon in IRMA's amended consensus
(`T`: the template's residue, `P`: the primer's).

| outcome | |
|---|---|
| `fixed` | artefact sample: `P` without flucut, `T` with it; a mixed call `T/P` without flucut counts as `P`. Also a control that carries the artefact in this run |
| `still wrong` | `P` with flucut |
| `unchanged correct` | `T` both ways (for an artefact sample: the run did not reproduce the artefact) |
| `broken`, `broken control` | `T` without flucut, `P` with it (an artefact sample, a control) |
| `artefact removed, no call` | `P` without flucut; with flucut IRMA masks the site, but at least `min_reads_at_site` reads at it are at least `min_fraction_true` `T` and under `max_fraction_primed` `P` |
| `artefact masked (low qual)` | the same, with some `P` reads remaining, on reads of median quality under `low_read_quality` |
| `no call (low depth)` | no call without flucut, on a gene of median depth under `low_depth` |
| `needs review` | a mixed call or another amino acid with flucut, or isolates of the barcode that disagree on the role |
| `failed` | no call, not explained by a low depth |

## Results

`results/summary/`:

| file | content |
|---|---|
| `samples.tsv` | one row per sample: the sheet's data, the call, read counts and origin at the site for each IRMA run (`no_flucut_*`, `flucut_*`), the outcome, its reason and remarks |
| `codon_shares.tsv` | the reads at the site carrying the primer-derived codon (AAA), pooled over the samples called K or I/K without flucut, the artefact samples of the sheet (all, and those with a call in both runs) and the controls, without and with flucut; and the median ratio of the haemagglutinin depth with / without flucut |
| `site_calls.tsv` | the site tables of all samples, one row per sample and IRMA run |
| `flucut_classes.tsv` | the reads flucut wrote, by class (full, internal, deletion, other), and its subtype |
| `subtypes.tsv` | the subtype of each sample from the sheet, flucut and IRMA with and without flucut, and whether flucut and IRMA agree |
| `ha_coverage.tsv.gz`, `coverage_agreement.tsv` | per position of the gene's reference: the depth measured by mapping every read and the depth flucut predicts, by read origin, and the depth of each IRMA run; how well the prediction agrees |
| `progress.tsv` | per sample and step: `✓` and the time taken, where the step's log has it |
| `consensus_*.tsv`, `marker_table.tsv` | the whole-genome comparison, for the pairs `trimming` (raw reads against flucut) and `deletion_reads` (all reads against the 5' terminal reads only): changed positions, by sample, by segment, flucut's markers before and after, the residues the reads of each run carry at the markers, and what produced the numbers (`consensus_provenance.tsv`); see `eval-tools/sample-runner/docs/outputs.md` |

`results/report/`: `flucut_report.html` (one page, figures embedded),
`tables/` (the tables of the page: outcome counts, the confusion of the
calls, rates with exact binomial intervals, the samples, failures and
edge cases, the samples of the sheet not analysed, subtypes, read
classes), `figures/` and `flucut_report.zip`.

The subtype flucut names for each sample is read from its
`flucut/flucut_summary.json` and written to `flucut_subtypes.tsv` (with
the flucut version and the reference set), so the dataset needs no table
for it. Coverage: the predicted depth and its agreement with the measured
one come from the predictions summary, the IRMA depths from
`irma_comparison/`; a sample without a predictions summary has measured
and IRMA coverage only.

## Scripts

| script | role |
|---|---|
| `scripts/study_context.py` | the dataset, the settings and the paths of each sample's outputs |
| `scripts/outcomes.py`, `scripts/site_outcomes.py` | the outcomes and the remarks, from the residues and thresholds |
| `scripts/sample_inputs.py` | the samples table, the site calls and the read classes |
| `scripts/progress.py`, `scripts/step_times.py` | the steps done and their times, from the outputs and the logs |
| `scripts/subtypes.py`, `scripts/coverage.py`, `scripts/consensus_summary.py` | the subtype, coverage and whole-genome tables |
| `scripts/collect_results.py`, `scripts/collect_consensus.py` | the `collect` step |
| `scripts/make_report.py`, `scripts/report_*.py` | the `report` step: the data, text, figures, coverage plots, genome-wide section, methods and HTML |
| `scripts/bundle_report.py` | the `bundle` step |

Why `progress.tsv` is not sample-runner's step table: that table says
only whether each step of sample-runner's own steps is done; the times
here come from the logs of the steps the stored outputs were made with.

Tests: `make test` in `code/studies`.
