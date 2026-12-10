# Classifier calls

Does the way a consensus was made change what a surveillance laboratory
would conclude from it, and not only which bases it holds? This
evaluation runs three classifiers on the consensus sequences of two
*arms* of each sample (two IRMA runs: for example on the raw reads and
on the reads flucut wrote) and counts the samples whose call differs:

- **Nextclade**, with an H5 haemagglutinin dataset: the clade, the HA
  cleavage site, the pathotype it implies, the QC status. It is run on
  the HA of the samples whose IRMA reference is H5; for any other sample
  its calls are `n/a` (it does not apply);
- **VADR**, with the influenza models (the validation GenBank runs on a
  submission): which segments pass, which alerts fail a segment and
  which are raised, the HA subtype group;
- **FluMut**: the list of markers found, on the influenza A segments; for
  an influenza B sample the call is `n/a`. VADR runs on every sample.

Nothing is assembled here: the consensus sequences are read from the
IRMA runs the dataset names. flucut itself makes no clade and no
pathotype call; these are the classifiers' calls on the consensus.

## Terms

- **Pair**: two dataset columns, each naming an IRMA run of every
  sample; the calls of the second arm are compared with those of the
  first, so a change is read first -> second.
- **Amended consensus**: IRMA's `amended_consensus/*.fa`, the sequence
  a laboratory deposits, with the positions below IRMA's depth threshold
  masked (N). **Plain consensus**: IRMA's `<segment>.fasta`, the same
  assembly without that masking. Each is compared on its own; a call can
  change on the amended consensus where no called base does, because a
  position became masked.
- **Pathotype**: polybasic when at least four of the residues Nextclade
  reports before the cut are R or K (the rule the H5 dataset's polybasic
  motif encodes), monobasic otherwise, `unreadable` when one of them
  could not be read (X).

## Run

```bash
code/studies/classifier_calls/run.sh \
    --settings code/studies/classifier_calls/settings/trimming_and_full_templates.yaml \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/classifier_calls/inhouse_nanopore

code/studies/classifier_calls/run.sh \
    code/datasets/public_runs_irma/dataset.yaml results/studies/classifier_calls/public_runs_irma
```

The classifiers come from their own conda environment, made once:

```bash
mamba env create -p .conda/classifiers \
    -f code/studies/classifier_calls/envs/classifiers.yml
```

`run.sh` finds it at `.conda/classifiers` beside the repository, or at
`CLASSIFIERS_ENV`. It holds VADR and FluMut. Nextclade is the one of the
environment of `published_tools_comparison`
(`code/studies/published_tools_comparison/envs/published_tools.yml`, made
at `.conda/published_tools`), so that both evaluations run the same
Nextclade; `NEXTCLADE` names another program. `THREADS` sets the threads
of Nextclade and VADR; VADR is the slow step.

| step | what it does |
|---|---|
| `arms` | `results/arms.tsv`: the IRMA run of each arm of each pair; each sample gets a short key (the pair's initial and the sample's rank: `t001`) that names its sequences |
| `sequences` | the consensus of each arm as FASTA (`work/<kind>/fasta/<pair>.<arm>.fasta`; `.ha.fasta`: the H5 HA, for Nextclade; `.flumut.fasta`: the influenza A segments, for FluMut), and `results/<kind>/segments.tsv`: each segment's IRMA reference, length and called bases |
| `nextclade`, `vadr`, `flumut` | each classifier on every arm (`work/<kind>/<classifier>/`) |
| `calls` | `results/<kind>/calls/`: one call per sample and arm (`calls_sample.tsv`), per segment (`calls_segment.tsv`), per FluMut marker (`calls_markers.tsv`) |
| `compare` | `results/<kind>/tables/`: what differs between the arms (below) |
| `groups` | `results/<kind>/tables/changes_by_group.tsv`: per pair, platform (the dataset's column `platform`) and influenza virus, and per classifier: the samples it applies to and those whose call differs |
| `crosstab` | only when the dataset gives `consensus_changes`: the changed consensus positions beside the changed calls (below) |
| `figure` | `results/<kind>/classifier_changes.pdf` and `.png`: per pair and call, the samples whose call differs |
| `versions` | `results/versions.tsv`: the version of each classifier, the Nextclade dataset and its tag, the VADR models and options, FluMut and FluMutDB; `results/classifiers_environment.txt`: the exact packages of the classifier environment |

`<kind>` is `amended` or `plain`. The number of an amended consensus file
is its segment number; a segment IRMA did not assemble has no file.

## Result tables (`results/<kind>/tables/`)

| table | content |
|---|---|
| `summary_counts.tsv` | per pair and call: samples compared (those the tool applies to), samples it does not apply to (`n/a` in both arms), samples whose call differs, and which |
| `differences.tsv` | one row per sample and call that differs, with the value of each arm and what is found in one arm only |
| `marker_changes.tsv`, `alert_changes.tsv` | per FluMut marker, and per segment and VADR alert: the samples in which it is found in one arm only |
| `cleavage_changes.tsv` | the samples whose cleavage site or pathotype differs |
| `arm_totals.tsv` | each arm as a whole: segments passing VADR, clades called, polybasic and unreadable sites, markers found |
| `alert_totals.tsv` | per VADR alert: the segments raising it in each arm |
| `crosstab_samples.tsv`, `crosstab_summary.tsv` | with `consensus_changes`: per sample, the changed positions (in and out of a marker's reported window), flucut's marker calls changed, and the classifier calls changed; the samples grouped by whether a changed position lies in a marker window and, given `consensus_markers`, by what became of the marker calls (a reported residue differs; a marker is readable in one arm only; only a marker's anchor changes; nothing changes) |

## Settings

`settings.yaml` (the default) compares raw reads with flucut-trimmed
reads; `settings/trimming_and_full_templates.yaml` adds the pair of all
reads against the 5' terminal reads only.

```yaml
pairs:
  - name: trim                          # names the pair in every table
    title: raw reads against flucut-trimmed reads   # its panel's title
    arms:                               # first, second: dataset columns
      - {name: raw, column: irma_untrimmed_dir}
      - {name: flucut, column: irma_dir}
    changes_pair: trimming              # its name in consensus_changes
consensus: [amended, plain]             # the consensus kinds compared
polybasic_min_basic: 4                  # R or K that make a site polybasic
vadr_options: [--split, -r, --atgonly, --xnocomp, --nomisc,
               --alt_fail, "extrant5,extrant3", --mkey, flu]
```

## What the dataset must give

| | |
|---|---|
| columns | `sample`, and the columns of every pair of the settings (an IRMA run directory each); `run`, `barcode`, `role` are copied into the tables when given |
| `tools` | `nextclade_dataset` (a Nextclade dataset directory), `vadr_models` (a VADR model directory) |
| `resources` (optional) | `consensus_changes`: the consensus positions that differ between the arms (columns `pair`, `sample_id`, `segment`, `gene`, `markers`); `consensus_markers`: flucut's marker calls in each arm (`pair`, `sample_id`, `marker`, `value_before`, `value_after`, `attention_changed`, `anchor_changed`) |

Tests: `make test` in `code/studies`.
