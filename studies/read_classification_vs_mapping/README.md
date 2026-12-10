# Read classification against mapping

flucut gives each read end an origin (terminal, internal priming, or
none found) and each read a class, without aligning the read. The
mapping check (`eval-tools/amplicon-classifier`,
`eval-tools/predictions-eval`) maps every read with minimap2 and
classifies each end from its alignment. This evaluation compares the two
over every sample of a processed dataset: how often they agree, with
which TPR, FPR and precision, where flucut makes no call, and where it
is wrong.

Nothing is mapped and flucut is not run: the evaluation reads the
outputs each sample already has.

## Run

```bash
code/studies/read_classification_vs_mapping/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/read_classification_vs_mapping/inhouse_nanopore
```

| step | what it does |
|---|---|
| `summaries` | the tables and figures from the mapping summaries (about a minute for 100 samples) |
| `end_calls` | every amplicon end of every sample with the call of each method and its distance from the segment terminus, from the per-read tables (the slow step: `THREADS` samples at a time) |
| `check` | the counts recomputed from the end calls against those of the summaries (they must be equal) |
| `disputed` | the ends the two methods call differently, judged from the bases of the read (`results/disputed_ends/`, see [Where the two disagree](#where-the-two-disagree)) |
| `precision` | TPR, FPR, precision and F1 with intervals over the ends the mapping classifies, the ends it leaves undetermined, the internal calls by the primer flucut reports, the per-site distribution, the sites flucut misses and the internal calls the mapping cannot confirm, with their figures |
| `manuscript` | the tables as LaTeX and the TPR, FPR and precision as one data file, in `results/manuscript/` |
| `provenance` | `results/provenance.tsv`: the builds and settings behind the stored outputs |

`settings.yaml` names flucut's current built-in reference set, with which
the probes at the missed sites are compared beside the set of the stored
outputs. The bootstrap seed is fixed (`scripts/end_call_tables.py`).

## What the dataset must give

`samples.tsv`, one row per processed sample:

| column | |
|---|---|
| `sample` | required |
| `flucut_dir` | required: flucut's output (the trimmed reads, whose titles carry flucut's calls, and `flucut_summary.json`) |
| `classifier_dir`, `predictions_dir`, `irma_comparison_dir` | required: the outputs of sample-runner: `classifier_summary.json` and `reads.tsv.gz`, `predictions_summary.json` and, for the IRMA tables, `irma_summary.json`; merged by `predictions_eval.summary.merge()` |
| `run` | the sequencing run: the bootstrap resamples runs (a sample without one is a run of its own) |
| `irma_untrimmed_dir` | IRMA on the raw reads: the consensus the probes at missed sites are read from |
| `label` | the short name of the sample in tables and figures |
| `role`, `host` | labels the measures are also grouped by |
| `reads_source` | copied into `samples.tsv` |
| `subset` | a name: the samples sharing it are also summarised apart |

## Results

| file | content |
|---|---|
| `samples.tsv` | one row per sample: chemistry, subtype, reads, the builds behind its flucut output and mapping summary, and the counts of every comparison |
| `sample_measures.tsv` | the same with each agreement measure as a share (`<measure>`, with its numerator `<measure>_n` and denominator `<measure>_of`) |
| `measures.tsv` | the list of measures: meaning, numerator, denominator, and the table holding their values |
| `summary_measures.tsv` | each measure pooled over the samples, with median, range, quartiles and the worst sample; for all samples and for each subset |
| `summary_by_group.tsv` | the main measures by chemistry, subtype, role, read number, share of influenza reads, share of deletion amplicons and read quality |
| `summary_correlations.tsv` | rank correlation of each measure with those properties |
| `end_origin_counts.tsv`, `end_origin_pooled.tsv` | call of each amplicon end (terminal, internal, no primer; not located for flucut, undetermined for the mapping): flucut against the mapping, per sample and pooled |
| `read_class_counts.tsv`, `read_class_pooled.tsv`, `read_origin_pooled.tsv` | class of each amplicon: flucut against the mapping, per sample, pooled by category and pooled by the four read origins of the flucut report |
| `read_origin_by_primer_pooled.tsv` | the same pooled by read origin, with the class `internal_3p` split by the primer flucut found at its 3' end (Uni13 or Uni12) |
| `internal_sites.tsv` | the 200 largest internal priming sites of each sample, with their primer (Uni13 or Uni12) and the reads flucut reports there |
| `recurrent_sites.tsv` | the sites merged over the samples (same reference, end and primer, at most 5 bases apart) |
| `sites_only_flucut.tsv` | sites flucut reports where the mapping has none |
| `site_agreement.tsv` | one row per sample: reads at the listed sites by each method, sites missed, sites only flucut has |
| `segments.tsv` | one row per sample and segment: coverage by read origin drawn by flucut against the measured depth, state of the segment, complete amplicons |
| `irma_reads_by_kind.tsv`, `irma_reads_by_kind_pooled.tsv` | reads of each kind (as the mapping classes them) that IRMA assembled, in each IRMA run of the summaries |
| `end_calls/` | per sample, `<sample>.ends.tsv.gz` (`/` written `__`: ends by segment, both calls, both distances from the terminus and both primers as flucut's tags: `fl`, `fr` Uni13, `ff` Uni12 facing the 3' end) and `.sites.tsv.gz` (the ends either method calls internal, by position, with both primers); `consistency.tsv` |
| `end_calls/check.tsv` | per sample, the recomputed counts against those of the summaries, and the stored calls against their distances |
| `flucut_references.tsv` | flucut's reference records, with the bases of the conserved termini each carries |
| `precision_recall/confusion_matrix.tsv` | the cross-table of the end calls: one row per call of flucut, one column per class of the mapping, then the undetermined ends and the ends not compared |
| `precision_recall/pooled.tsv` | TPR (recall), FPR, precision and F1 of each class and end, with Wilson and run-bootstrap intervals, per-sample and per-run spread; all samples, each chemistry, each segment, and each primer the mapping finds at the end (Uni13, Uni12; the ends where it finds none are in neither, see *Internal calls by primer* under [How agreement is defined](#how-agreement-is-defined)) |
| `precision_recall/internal_by_flucut_primer.tsv` | flucut's internal calls by the primer flucut reports (Uni13, Uni12, all): true calls, false calls, missed calls (under the mapping's primer), precision and TPR with Wilson and run-bootstrap intervals, per end |
| `precision_recall/excluded.tsv` | the ends the mapping leaves undetermined, per stratum and end: how many, their share of the paired ends, and flucut's calls of them |
| `precision_recall/not_located.tsv` | the ends flucut calls not located, per stratum and end: how many, their share of the ends the mapping classifies, and the mapping's calls of them |
| `precision_recall/per_sample.tsv`, `per_run.tsv`, `same_origin.tsv` | the same per sample and segment, per run, and the agreement on jointly classified ends with its intervals (also: of the ends both call internal, the share with the same primer) |
| `sites/listed_sites.tsv`, `agreement_by_distance.tsv` | the sites of `internal_sites.tsv` with their distance from the terminus; the measure of `site_agreement.tsv` within and beyond the terminal window (10 bases) |
| `sites/sites_read_by_read.tsv`, `distribution.tsv`, `recurrent_read_by_read.tsv` | every site of every sample, read by read: what flucut called the mapping's internal ends there; the distribution of the share found; the sites merged over the samples |
| `sites/missed_site_probes.tsv` | the probe flucut reads at the sites it misses, against the references of the stored outputs and the current built-in ones |
| `sites/unconfirmed_calls.tsv`, `opposite_calls.tsv` | the 5' ends flucut calls internal where the mapping finds no primer, by what the mapping saw there; those it calls internal and the mapping terminal, by where flucut placed the probe |
| `disputed_ends/` | `samples.tsv` (the samples read, with their folders), `disputed.tsv.gz` (one row per disputed end), `verdicts.tsv` (the counts by end, by the two calls and by what the reads said) |
| `manuscript/` | `end_calls.tex`, `read_end_rows.tex`, `measures.tex`, `site_distribution.tex`, `end_call_precision_recall.tsv` |
| `provenance.tsv` | the builds and settings behind the stored outputs |
| `figures/` | `agreement_by_sample`, `priming_site_reads`, `site_agreement` (PDF, PNG) |

## How agreement is defined

- **What is shared, what is not.** The mapping (amplicon-classifier)
  uses flucut's names of the classes, flucut's terminal window (10
  template bases from the conserved terminus), flucut's threshold of a
  deletion read (80 bases) and flucut's precedence between amplicon
  classes, because these define the classes. How it finds a primer and
  places an end is its own, read from the alignment of the whole read
  (`eval-tools/amplicon-classifier/docs/method.md`). An end with a
  primer is *terminal* or *internal*, an end without one has *no
  primer*; an amplicon is `terminal_5p`, `internal_5p`, `internal_3p`,
  `deletion`, `fragment`, `unplaced_amplicon` or `unplaced_fragment`.
- **Undetermined ends.** Where the alignment cannot tell the class of an
  end, the mapping calls it *undetermined*: so is an end whose primer
  lies beside read bases that neither align nor match the terminus, as
  the mapping cannot say where it lies. These ends are excluded from
  every score and reported beside every table
  (`precision_recall/excluded.tsv`): how many, their share of the paired
  ends at that side, and what flucut called them.
- **End calls.** Each amplicon has a 5' end (Uni12 side) and a 3' end
  (Uni13 side). The ends of a part flucut wrote and of the amplicon the
  mapping finds there are paired by their place in the read (flucut
  writes reads in their original orientation, the left end of a read of
  the minus strand at its end), and named by the side the mapping gives
  them. "Same origin" counts the ends both call terminal or internal.
- **TPR, FPR, precision**, for each class of the mapping (terminal,
  internal, no primer) and end, over the ends the mapping classifies:
  TPR (recall), of the ends the mapping calls c, those flucut calls c;
  FPR, of the ends the mapping calls another class, those flucut calls
  c; precision, of the ends flucut calls c, those the mapping calls c
  (`precision_primer_seen`: over the ends the mapping calls terminal or
  internal). FPR stays readable where a class is rare, as internal 3'
  ends are; precision does not. Ends not compared (split otherwise, not
  influenza) are counted apart, the same way for both ends. flucut's
  *not located* ends (a primer whose site it cannot tell) are no class
  of the mapping: they count against its other calls, and are reported
  as a share of its calls with what the mapping says of them
  (`precision_recall/not_located.tsv`), not scored.
- **Intervals.** Samples of one sequencing run share library
  preparation, flow cell and basecalling, so they are not independent.
  The run-bootstrap intervals are percentiles of 2,000 resamples of the
  runs (the samples of a run drawn together); the Wilson intervals treat
  every end as independent.
- **Read class.** The categories are the same seven on both sides (the
  table is square), and are also reduced to the four read origins of
  the flucut report: 5' terminal, internally primed, internal
  deletion, other. An amplicon whose deciding end the mapping leaves
  undetermined is `undetermined`, a column of its own. Only amplicons
  that both methods delimit in the same way are compared; reads that
  flucut splits into a different number of amplicons are counted apart,
  and a read that does not map is the mapping's `unplaced_amplicon` or
  `unplaced_fragment`.
- **Coverage.** For each segment, the depth flucut draws by read origin
  against the depth measured from the alignments: ratio of the means,
  mean absolute difference per position as a share of the measured
  depth, and the depth drawn under another origin than the measured
  one. The state of a segment (complete, partial, low depth) is derived
  from the measured depth with flucut's own rule and compared with the
  state flucut reports.
- A share over fewer than 20 cases is not used for the per-sample
  median and range (it still enters the pooled counts).

The measures follow those of the mapping check
(`eval-tools/predictions-eval/docs/report.md`). One differs on purpose:
`internal_5p_confirmed` counts only ends where the mapping also finds a
primer; `internal_5p_confirmed_or_primer_seen` is the stricter measure
of the report of predictions-eval, which counts an end without a primer in the
mapping against flucut.

**Recomputed ends.** The ends recomputed from the per-read tables
(`end_calls/`) are paired as the mapping check pairs them: a part
flucut writes is compared with the piece of the read the mapping finds
in the same place, when flucut writes as many parts as the mapping
finds pieces, and a part facing an amplicon that does not map is not
compared. The compared ends are therefore those of the summaries, cell
for cell; `end_calls/check.tsv` shows it per sample. The tables by
segment and by primer use the recomputed counts; the pooled and
per-chemistry figures use the counts of the summaries.

**Internal calls by primer.** Two tables split the internal calls by
primer (Uni13, Uni12), and they answer different questions.

- `precision_recall/internal_by_flucut_primer.tsv` counts every end
  flucut calls internal, true or false, under the primer flucut
  reports there (its tags: `fr` Uni13; `ff` Uni12, and `fl` Uni12 at an
  end flucut takes for the other side of the amplicon). An internal end
  flucut misses has no primer of flucut's, so it is counted under the
  primer the mapping finds. The rows of each end sum to the `all
  samples` row of `pooled.tsv`; the script stops with an error if they
  do not.
- The strata `primer of the mapping, ends where it finds one` of
  `pooled.tsv` split the ends by the primer the mapping finds. An end
  where the mapping finds no primer is in neither row, so the false
  internal calls at such ends are left out and these rows do not sum
  to the total.

## Where the two disagree

Neither method is the truth: both say where a read end lies by a position
on a reference, and they need not choose the same reference record, so a
disagreement can be a difference of coordinates instead of a difference of
judgement.

`scripts/disputed_ends.py` settles each disagreement from the read. For
every end the two call differently (paired by their place in the read,
as for the end calls) it takes the bases the read itself carries at that
end of the part, the primer already removed by flucut, and locates them
with edlib on both references: an end whose bases stop at most the
terminal window from the terminus of the segment is terminal, one whose
bases stop farther inside is internal. A part shorter than the probe
(45 bases) cannot be judged and its ends count as not placed, so the
counts of `verdicts.tsv` add up to the ends the two methods call
differently. It writes
`results/disputed_ends/` (step `disputed`); `verdicts.tsv` gives the
counts of the panel of disputed ends in the manuscript's figure of the
classification.

## Scripts

| script | role |
|---|---|
| `scripts/summaries.py` | the samples of the dataset, loading of the summaries, shared names |
| `scripts/sample_table.py` | `samples.tsv` |
| `scripts/count_tables.py` | end-origin and read-class counts |
| `scripts/priming_site_tables.py` | internal priming sites |
| `scripts/segment_table.py` | `segments.tsv` |
| `scripts/irma_table.py` | reads assembled by IRMA |
| `scripts/sample_measures.py` | measures as shares, per sample; `measures.tsv` |
| `scripts/summarise.py` | pooled values, ranges, groups, correlations |
| `scripts/figures.py` | figures of the summaries |
| `scripts/flucut_references.py` | termini of flucut's reference records (with the code of `eval-tools/amplicon-classifier`) |
| `scripts/end_calls.py` | the ends of each sample from the per-read tables |
| `scripts/end_call_tables.py` | loading of those tables, scores, bootstrap, the definitions of the end-call measures |
| `scripts/check_end_calls.py` | recomputed counts against the summaries |
| `scripts/precision_recall.py` | TPR, FPR, precision, F1, intervals, the excluded ends, flucut's not-located ends, confusion matrix |
| `scripts/internal_by_primer.py` | internal calls by the primer flucut reports |
| `scripts/site_distribution.py` | the per-site distribution, read by read |
| `scripts/unconfirmed_calls.py` | internal calls the mapping cannot confirm |
| `scripts/missed_sites.py` | the probe at the missed sites against the references |
| `scripts/disputed_ends.py` | the ends the two methods call differently, judged from the bases of the read |
| `scripts/figures_precision.py` | figure of the sites |
| `scripts/manuscript_files.py` | the LaTeX tables and the data file |
| `scripts/provenance.py` | `provenance.tsv` |

Tests: `make test` in `code/studies`.
