# Evaluations of flucut

Each directory here is an *evaluation*: a program that takes a dataset
and measures something about flucut on it, such as how it trims, what it
chooses, or how its calls compare with an independent method. An
evaluation holds code only: no sample names, no paths of this machine, no
numbers and no findings. The data and the results live outside the
repository:

```
flucut/
  code/studies/<evaluation>/   this repository: run.sh, scripts/, tests/, README.md
  datasets/<dataset>/          dataset.yaml, samples.tsv, README.md
  results/<evaluation>/<dataset>/
                               the output of one run, with a README of that
                               run: dataset, commit, machine, what was found
  .conda/studies/              the environment (make env)
```

On the machine these evaluations were written on, `flucut/` is
`/home/baia/prj/flucut`.

## Quick start

```bash
cd code/studies
make env                      # once: the environment of envs/analysis.yml
make test                     # the tests of every evaluation

cd ../..
code/studies/scheme_detection/run.sh \
    code/datasets/public_protocol_runs/dataset.yaml \
    results/studies/scheme_detection/public_protocol_runs
```

Every evaluation runs the same way:

```
run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
```

- Without steps, all its steps run in order; `run.sh` without arguments
  lists them.
- The settings file gives what is measured (arms, thresholds, seeds);
  without `--settings`, the evaluation's own `settings.yaml` is used, if
  it has one.
- The output directory must be new or empty, or one this evaluation has
  already written for the same dataset and settings (to run further steps
  or run a step again). A directory holding anything else is refused, so
  no result is overwritten. A folder `previous_results/` in it is allowed:
  an earlier run moved aside to be compared with the new one.
- flucut is `bin/flucut` of this repository (build it with `make`), unless
  `FLUCUT` names another program. The Python is that of the environment
  (`STUDIES_PYTHON` overrides it). `THREADS` and `JOBS` set the
  parallelism.

The output directory holds `results/` (tables, figures, sorted so that
two runs give the same tables), `work/` (intermediate files), `logs/` (the
messages of each step) and `run_info/`: the commit of the repository, the
checksum of the flucut program, the machine, the date, the exact package
versions, copies of the dataset and settings files, and the steps run.

## The evaluations

| evaluation | measures |
|---|---|
| [`chosen_reference_identity`](chosen_reference_identity/README.md) | on simulated reads, the identity of the reference flucut chooses for each segment to the true genome, against the closest reference of its set |
| [`classifier_calls`](classifier_calls/README.md) | the calls of Nextclade, VADR and FluMut on the consensus of two arms of each sample (two IRMA runs), and the samples whose call differs |
| [`cleavage_site_verdicts`](cleavage_site_verdicts/README.md) | what flucut reads at the haemagglutinin cleavage site and how far its verdict rule holds up: the thresholds refitted and evaluated on samples they were not fitted on, and the residues read against a deposited haemagglutinin |
| [`consensus_by_deletion_handling`](consensus_by_deletion_handling/README.md) | the IRMA consensus with the deletion reads kept whole, left out with the other non-full reads, cut at their junctions, or left out alone, and corrected by read class: the arms compared with each other, and scored against the truth on simulated mixtures of full and DI genomes |
| [`consensus_changes_by_trimming`](consensus_changes_by_trimming/README.md) | the positions where trimming changes the IRMA consensus of a run, and the read evidence at each that internal priming causes the change |
| [`consensus_recount_by_read_class`](consensus_recount_by_read_class/README.md) | the consensus changes the deletion reads cause, recounted without the deletion reads whose junction lies near a primer, and the alleles of each read class at them |
| [`consensus_site_vs_reads`](consensus_site_vs_reads/README.md) | how the consensus of each assembly reads at one site of a gene (by default the haemagglutinin cleavage site, found by the fusion peptide), against the reads of each flucut class that cross it |
| [`deletion_detection_vs_dipscan`](deletion_detection_vs_dipscan/README.md) | flucut's deletion reads against DIPScan's breakpoints and the simulated deletions, on the same paired Illumina reads |
| [`deletion_junction_features`](deletion_junction_features/README.md) | the junctions of the reads with an internal deletion: recurrence across samples and libraries, microhomology, and distance to the priming sites, each against a null |
| [`deletion_share_vs_labels`](deletion_share_vs_labels/README.md) | flucut's share of deletion reads per segment beside labels made without it (curators' flags, a deletion caller's breakpoints) |
| [`fusion_peptide_anchor`](fusion_peptide_anchor/README.md) | how uniquely the fusion-peptide anchor sits in panels of haemagglutinin records, and what the records without the peptide carry in its place |
| [`marker_fallback_measure`](marker_fallback_measure/README.md) | the marker calls of several flucut builds scored as TP, FP, FN and TN against FluMut and the cleavage-site script on the IRMA consensus and against the genome of simulated samples, the calls that change between two builds, and their wall time |
| [`offlu_cleavage_motifs`](offlu_cleavage_motifs/README.md) | the cleavage-site motif of the reads, and of reference sequences, compared with the table of OFFLU of reported H5 and H7 motifs, and how long a site is read whole at several error rates |
| [`outcome_statistics`](outcome_statistics/README.md) | statistics of outcomes other evaluations measured, with the samples clustered by run: exact and run-resampled intervals of proportions, an outcome against a property of the sample with depth and run effects, and the Benjamini-Hochberg correction of per-position tests |
| [`primer_error_allowance`](primer_error_allowance/README.md) | what flucut finds with each error rate allowed in a primer (`-e`), and the primers it keeps finding at segment termini |
| [`primer_starts_by_mapping`](primer_starts_by_mapping/README.md) | where reads begin with a primer, found by mapping the raw reads: internal sites with primer-derived bases, segment ends primed by another pair, and flucut's sites beside them |
| [`priming_site_codon`](priming_site_codon/README.md) | at one internal priming site, the codon in the reads primed there and in the reads spanning it, the read starts at the site against the rest of the reference, and the codon of the IRMA consensus before and after trimming, run by run |
| [`published_tools_comparison`](published_tools_comparison/README.md) | flucut's marker and cleavage-site calls beside those of FluMut, Nextclade and the cleavage-site script of Nextstrain, on the IRMA consensus of each sample |
| [`read_order_shuffle`](read_order_shuffle/README.md) | the reference of each segment, the subtype and the primer scheme flucut chooses from the reads of a Nanopore sample in the order of the file, in random orders and from the first reads alone |
| [`read_classification_vs_mapping`](read_classification_vs_mapping/README.md) | flucut's read-end origins and read classes against those of a mapping (the mapping check), from the stored outputs of a processed dataset |
| [`residue_calls_by_trimming`](residue_calls_by_trimming/README.md) | the call at one residue a primer writes inside a gene, without and with trimming, sample by sample and by sample group, with the outcome of each sample, and beside it flucut's read classes, the gene's coverage, the subtype and the genome-wide comparison of the two consensus sequences |
| [`scheme_detection`](scheme_detection/README.md) | the primer scheme flucut chooses (`-s auto`) against the protocol's |
| [`subtype_reads`](subtype_reads/README.md) | what flucut reports about the HA and NA subtypes of the first reads: reads of a second subtype, scattered reads and the distant reference, against the truth on simulated mixes and against the consensus identity on sequenced samples |
| [`subtype_support_by_read_class`](subtype_support_by_read_class/README.md) | which HA and NA subtype the reads of each flucut read class support, aligned to a panel of every subtype; for a few samples whose subtype is in doubt |
| [`three_prime_internal_priming`](three_prime_internal_priming/README.md) | the 3' internal priming sites on the coordinates of the untrimmed IRMA consensus, the consensus changes of trimming at a site, and the bases of the reads that end at the recurrent sites against those that span them |
| [`trimmed_consensus`](trimmed_consensus/README.md) | the IRMA consensus of the raw, the trimmed and the deletion-free reads of each sample, compared; what flucut reports when trimming |
| [`trimming_comparison`](trimming_comparison/README.md) | the trimmed reads of two or more ways of running flucut, read by read, and against the truth on simulated reads (by kind of read, and over the seeds of a simulation) |

The comparison of flucut with other trimmers on simulated reads runs the
same way, from `code/benchmark/trimmers/run.sh` (see its README), with the
benchmark's other scripts.

## Datasets

A dataset is a directory with a `dataset.yaml`:

```yaml
name: public_protocol_runs
description: Public influenza A runs whose protocol and platform differ.
virus: A                  # A or B
samples: samples.tsv      # one row per sample
isolates: isolates.tsv    # optional: the isolates of each sample
resources:                # optional: other files, by name
  sites: sites.tsv
tools:                    # optional: programs and databases of this machine
  irma: /opt/irma-1.4.0/flu-amd/IRMA
```

`samples.tsv` is tab-separated with a header, one row per sample, and
must have the column `sample`. Other columns have fixed names, and each
evaluation's README says which it needs:

| column | meaning |
|---|---|
| `reads_1`, `reads_2` | the reads (a FASTQ file or a directory of them); `reads_2` for the second reads of a pair |
| `platform` | `nanopore` or `illumina` |
| `run` | the sequencing run (samples of a run are not independent) |
| `protocol`, `primer_scheme` | the amplification protocol, and its scheme as flucut names it |
| `flucut_options` | options of flucut for this sample (e.g. `-p illumina`) |
| `truth` | simulated reads: the directory of `read-simulation simulate` |
| `flucut_dir`, `irma_dir`, `irma_untrimmed_dir`, `log_dir` | flucut's output for the sample, IRMA on the reads flucut wrote and on the raw reads, and the logs of the steps |
| `classifier_dir`, `predictions_dir`, `irma_comparison_dir`, `site_dir`, `consensus_dir` | the outputs of the later steps of a processed sample: the classifier's summary, the predictions summary, the comparison of the two IRMA runs, the site table and the whole-genome consensus tables |
| `irma_full_templates_dir`, `flucut_classes_dir` | IRMA on the 5' terminal reads only; flucut's reads written by class (`--by-category`) |
| `isolate_path` | the GenBank records of the sample's isolate |
| `trimmings_dir` | the reads, mappings and IRMA runs of each way the sample was trimmed |
| `label`, `role`, `host`, `subset` | labels for tables and groupings |
| `mixed_with` | another virus the sample holds, if any (empty: one virus) |
| `chemistry`, `subtype`, `pathotype` | what the sample is, where it is known independently of flucut |
| `deposited_ha_path` | a record deposited for the same virus, to compare a call with |
| `panel_path` | a panel of reference sequences, where the samples of a dataset are sequence sets rather than reads |
| `series` | samples tabled apart and never pooled with those of another series (e.g. simulations of different depth) |
| `genome`, `minor_genome`, `minor_share`, `error_rate`, `seed`, `minor_seed`, `mix_seed`, `reads_per_segment`, `na_reads` | a sample simulated by the evaluation instead of read from a file (see `subtype_reads`) |

Paths are absolute or relative to the dataset file; the reads stay where
they are. The programs an evaluation runs that are not in its conda
environment (IRMA, dorado, a classifier's database) are named under
`tools`, so that the paths of one machine stay in the dataset file and
never in the evaluation. A dataset may also carry things that tie it to one laboratory
or one publication, such as a protocol label, a truth table or a list of
expected residues: those belong in the dataset file, never in an
evaluation.

## Adding an evaluation

1. Make `code/studies/<what it measures>/` with `run.sh`, `scripts/`,
   `tests/` and a `README.md` saying what it measures, what the dataset
   must give, how to run it and what each result file holds. Name it by
   what it measures, not by a dataset or a finding.
2. `run.sh` sources `../lib/study.sh`, defines its steps as functions
   `step_<name>`, lists them in `STEPS`, may define `study_requirements`
   (e.g. `dataset_require sample,reads_1`), `study_setup` (run before the
   steps) and `DEFAULT_STEPS` (the steps run when none is named, if not
   all: a timing runs only when named), and ends with
   `study_main "$@"`. It reads the dataset with `dataset_samples` and
   `dataset_get`, the settings with `settings_get` and `settings_list`
   (see `lib/study.sh`), the programs with `dataset_tool`, and writes
   into `$OUT/results` and `$OUT/work`.
3. Scripts import what is about running an evaluation from
   `lib/studylib/` (the dataset file, the settings, the pieces flucut
   writes, the tables of flucut's summaries, writing tables sorted, and
   a few helpers: `read_frame`, which reads a table into pandas without
   turning the segment `NA` into a missing value, and the
   one-sequence and no-duplicate-name checks, FASTQ reading and
   translation with codons that are not three of ACGT read as `X`). All
   other sequence work uses Biopython (`Bio.SeqIO`, `Bio.Seq`), which is
   in the environment. `lib/fetch/` downloads the data of a dataset (ENA
   runs and their table, Zenodo files) with MD5 checks.
4. A report states what was measured: numbers, tables and figures come
   from the result files, and a condition ("no sample exceeded ...") is
   computed, not written. What the results mean goes into the README of
   the run in `results/`, not into the code.
5. Add tests to `tests/` and run `make test`.

## Live and final reports

Every study run writes, in its output folder, `live_report.html` (the
steps done and running, the result tables and reports written so far,
the end of the running step's log; refreshed every minute while a step
runs) and, once every step has ended well, `study_report.html`: the
report of the whole study, with its README, its own report where it has
one, every result table and its figures (`lib/studylib/live_report.py`,
`lib/studylib/study_report.py`).
