# Run time

The wall-clock time and peak memory of each step of the processing of a
dataset: flucut, the mapping-based check (the mapping check), IRMA on the
reads written by flucut and IRMA on the raw reads. They are read from the
logs the processing wrote, where each command was run under GNU time
(`/usr/bin/time -v`): the last timed command of `<log_dir>/<step>.log`
(`flucut.log`, `posthoc.log`, `irma_flucut.log`, `irma_no_flucut.log`).

Times depend on the machine and on its load when the processing ran; the
README of a run says which machine that was.

## Run

```bash
code/studies/run_time/run.sh datasets/inhouse_nanopore/dataset.yaml \
    results/run_time/inhouse_nanopore
```

| step | what it does |
|---|---|
| `logs` | `results/run_times.tsv`: seconds and peak memory (GB) per sample and step; `results/run_times_summary.tsv`: per step, the samples timed, total hours, median, shortest and longest time, highest peak memory |

## What the dataset must give

`sample` and `log_dir` (the directory of the sample's processing logs).
A sample or step without a timed log is left out.

Tests: `make test` in `code/studies`.
