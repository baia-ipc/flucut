# Cleavage-site verdicts

flucut reads the haemagglutinin cleavage site from the reads and says how
far to trust the reading: **firm**, **to confirm**, or **too few reads**.
Two numbers decide it — reads over the site and support at the site —
together with a condition, that the majority reads as the sample's own
haemagglutinin reference does. The support in the two control windows
beside the site is reported and does not decide; the evaluation can still
fit it as a third threshold.

This evaluation runs flucut on the samples of a dataset and measures that
rule:

- **what it does**, sample by sample and as verdict rates by chemistry
  and subtype;
- **how it holds up on samples it was not fitted on**, where the dataset
  gives a consensus reading of each sample: the three thresholds are
  refitted on part of the samples and applied to the rest, splitting
  whole sequencing runs;
- **what it reads against an independent record**, where the dataset
  names a deposited haemagglutinin for a sample.

The thresholds, the grid they are refitted on and the splits are in
`settings.yaml`.

Every split keeps a sequencing run whole: the errors at the site cluster
by run — the chemistry is a property of the flow cell, and a run which
fails tends to fail in more than one barcode — so a split which puts
barcodes of one run on both sides would evaluate the rule on samples it
has already seen in all but name.

## Run

```bash
code/studies/cleavage_site_verdicts/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/cleavage_site_verdicts/inhouse_nanopore
```

| step | what it does |
|---|---|
| `flucut` | flucut on the reads of every sample (with the sample's `flucut_options`); the cleavage-site part of its summary is kept in `results/sites/<sample>/cleavage_site.json`, the rest in `work/flucut/<sample>/`; a sample already read is skipped |
| `sites` | `results/sites.tsv`, `results/site_readings.tsv`, `results/verdict_rates.tsv` |
| `rule` | the refitting and the splits; runs where the dataset gives the resource `consensus_readings` |
| `deposited` | `results/deposited_comparison.tsv`; runs where the dataset gives the column `deposited_ha_path` |

The flucut program is `bin/flucut` of the repository, or `FLUCUT`.
`THREADS` (per flucut run) and `JOBS` (samples at once) set the
parallelism.

`scripts/compare_runs.py <one output dir> <another> [out.tsv]` lists the
samples whose reported site differs between two runs of the evaluation,
which is how a change in the program is shown to move no number.

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair |
| `flucut_options` | options of flucut for that sample (e.g. `-p illumina`) |
| `run` | the sequencing run; the splits keep it whole (a sample without one is a run of its own) |
| `chemistry`, `subtype` | what the sample is grouped by; where the dataset has neither, what flucut found in the reads is used |
| `deposited_ha_path` | a FASTA of the haemagglutinin deposited for the same virus |
| `pathotype` | `HPAI` or `LPAI` where it is established; the comparison then says whether the reading matches it |
| `ha_accession`, `strain`, `pathotype_source`, `project`, `platform`, `protocol` | copied into the comparison |

| resource | |
|---|---|
| `consensus_readings` | a table with one row per sample of how a consensus of the same sample reads at the site. `settings.yaml` names its sample column, the two columns that carry the labels — the consensus reads HA1 and HA2 in different frames at the site, and the consensus carries bases the reads do not — and the columns copied into `sites.tsv` |

The label comes from a consensus and the rule from the reads, so the two
are measured independently.

## Results

| file | content |
|---|---|
| `sites.tsv` | one row per sample: what the dataset and the consensus readings say about it, and what flucut reported (`fc_*`: verdict, reads over the site, supports, residues, nucleotides, the reference it compared with) |
| `site_readings.tsv` | the distinct readings flucut found in the reads of each sample, most frequent first |
| `verdict_rates.tsv` | firm, to confirm and too few reads by chemistry and by subtype, with the samples in which no site was read |
| `thresholds_fit.tsv` | the thresholds fitted on every sample beside the ones applied, and what each does on those same samples — a fit, not a performance — for both labels |
| `holdout.tsv` | one split into whole runs: fitted on one part, both rules evaluated on the other |
| `cross_validation.tsv` | leave-one-run-out and folds of whole runs: the thresholds each fold fits and what they do on the fold held out |
| `threshold_spread.tsv` | how far the fitted thresholds move between the folds |
| `out_of_fold.tsv` | every sample judged by the rule fitted without its own run |
| `held_out_verdict_rates.tsv` | the out-of-fold verdicts by chemistry and by subtype |
| `threshold_roles.tsv` | the samples kept from a firm verdict by each threshold alone, by more than one, and by the reference condition alone |
| `support_by_group.tsv` | the two supports by chemistry and by whether the consensus reads the site in one frame: how many samples lie below each threshold, and the median, smallest and largest support |
| `deposited_comparison.tsv` | per sample with a deposited record: the residues it carries in front of HA2, those flucut read, whether they are the same, whether the reading (monobasic or multibasic) is the same, and whether a basic residue stands just in front of the residues printed |

The fit maximises sensitivity + specificity − 1 over the grid. The three
thresholds are not jointly identified — a sample can be kept from firm by
any of them — so how many triples tie is written beside the chosen one,
and the least restrictive of them is taken.

Before anything is fitted, the rule as reimplemented here is checked
against the program: at the thresholds of `settings.yaml` it must
reproduce flucut's own verdict on every sample, or the step stops.

Tests: `make test` in `code/studies`.
