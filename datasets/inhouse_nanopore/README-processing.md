# flucut and the HA I351K artefact

Checks, sample by sample, whether flucut removes the HA I351K artefact.
The uni-12 primer also binds inside HA; reads primed there make IRMA
call K (AAA) at aa 351 instead of the true I. IRMA runs on the raw
reads and on the reads written by flucut, for the 104 samples of the
dataset `/home/baia/prj/flucut/code/datasets/inhouse_nanopore/` (chosen from
the GAKA sample sheet), and this folder builds a report from the
results.

It also compares the two consensus sequences over the whole genome, not
only at that residue: how many positions change in each segment, in
which direction, what the change does to the protein, whether the reads
say that trimming corrected the position or cost it, and whether the
position sits on one of the markers flucut reads (PB2 627 and 701, PA
38, NA 275, HA 226–228, M2 31, the NA stalk, the NS1 tail, the PB1-F2
frame, and the HA cleavage site). The same is done for the second pair
of consensus sequences, all reads against the full templates only, whose
differing positions come from the companion evaluation
`code/studies/consensus_by_deletion_handling`, whose results are under
`results/studies/consensus_by_deletion_handling/inhouse_nanopore/`.

**The result:** `results/report/flucut_I351K_report.html` (one file;
figures in `results/report/figures/` as PDF and PNG, tables in
`results/report/tables/` as TSV).

## Layout

| Folder | Content |
|---|---|
| `workflow/` | the report and the scripts that write the flucut and post-hoc reports again, their configuration (`config/config.yaml`) and environment, `TOOLS.md` (how flucut and IRMA are installed and run) |
| `results/<run>/<barcode>/` | per sample: `flucut/`, `irma/` (without and with flucut), `posthoc/` (the mapping check, flucut-posthoc 21ed02a), `site/ha_site.tsv`, `consensus/` (the whole genome, before and after) |
| `results/logs/` | one folder of logs per sample, and the log of each run |
| `results/summary/` | per-sample results collected in tables |
| `results/report/` | the report |
| `.conda/`, `.tools/` | the analysis environment and the flucut builds (generated, see `workflow/TOOLS.md`) |

The samples are processed by `eval-tools/sample-runner` of the flucut
repository, from the dataset file (`tools:` names the flucut build of
`.tools/`, `pipeline:` the settings); the dataset folder also holds the
sample sheet, the manifest and the script that builds it
(`sample_sheet/`, `scripts/build_manifest.py`).

## Quick start

From this folder:

```bash
# the report is the evaluation code/studies/residue_calls_by_trimming
# (see workflow/README.md); the commands here regenerate reports of
# the stored results:
workflow/run.sh flucut-batches  # flucut on the analysed barcodes of each
                                # run together: the run reports, linked
                                # from the report
workflow/run.sh flucut-subtypes # the subtype of every sample, named by
                                # flucut from the reads (--flucut,
                                # --references), for the report
```

To process samples (into a new folder; `results/` holds the numbers the
manuscript quotes):

```bash
D=/home/baia/prj/flucut/code/datasets/inhouse_nanopore/dataset.yaml
/home/baia/prj/flucut/code/eval-tools/sample-runner/sample-runner run -v \
    --only 20250528_Influenza_Run_12_R10/barcode02 $D /path/to/out
```

Two flucut builds are used (`workflow/config/config.yaml`): `flucut`
(commit 21ed02a) trims the reads that IRMA uses; `flucut_reports`
(commit 82e65ad) trims them the same way and writes reports with more
numbers, such as the median depth of the full templates of each segment.
The stored flucut reports of the samples were written with that build,
the trimmed reads being the same; `flucut-batches` uses it too. The
stored post-hoc reports were rendered by the post-hoc tool of commit
deeeff5 from the summaries of commit 21ed02a.

The report can be rebuilt at any time; samples not finished yet appear
as waiting (a sample whose step stopped with an error appears as
failed).

## Adding samples

Add rows to the sheet in the dataset folder, build the manifest again
(see its README), add the selected samples to its `samples.tsv`, process
them with sample-runner and build the report again.

## More

- [workflow/README.md](workflow/README.md): the outputs of each sample
  and how the report reads them.
- [workflow/TOOLS.md](workflow/TOOLS.md): versions, paths and commands
  of flucut and IRMA.
