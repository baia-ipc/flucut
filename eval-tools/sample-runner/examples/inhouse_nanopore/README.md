# The I351K validation: what is here

The report on the 104 samples is the evaluation
`code/studies/residue_calls_by_trimming` of the flucut repository. Run
it on the dataset file (`code/datasets/inhouse_nanopore/dataset.yaml`):

    code/studies/residue_calls_by_trimming/run.sh \
        code/datasets/inhouse_nanopore/dataset.yaml \
        results/studies/residue_calls_by_trimming/inhouse_nanopore

The samples are processed by `code/eval-tools/sample-runner`; the
dataset folder describes them. `results/` (the per-sample outputs, the
logs, `summary/` and `report/`) is stored as it was made and is read by
the evaluation and by the dataset's resources; it is not written again.

## What remains here

Scripts that regenerate reports of the stored results with pinned
flucut builds (commands of `run.sh`; builds and commits in `TOOLS.md`
and `config/config.yaml`):

| command | script | what it does |
|---|---|---|
| `flucut-batches` | `scripts/flucut_batches.py` | flucut on the analysed barcodes of each run together, for the run reports `results/<run>/flucut_batch/` that the report links to (resource `run_reports`) |
| `flucut-subtypes` | `scripts/flucut_subtypes.py` | the subtype flucut names for each sample, `results/summary/flucut_subtypes.tsv` (resource `flucut_subtypes`) |

`TOOLS.md` says how flucut and IRMA were run and with which versions.
