# Run time

The wall-clock time and peak memory of each step of the processing of a
set of samples: flucut, the mapping (amplicon-classifier), the comparisons of
IRMA and of flucut with the mapping, IRMA on the reads written by flucut
and IRMA on the raw reads. They are read from the logs
the processing wrote, where each command was run under GNU time
(`/usr/bin/time -v`): the last timed command of `<log_dir>/<step>.log`
(`flucut.log`, `classifier.log`, `irma_comparison.log`, `predictions.log`,
`irma_flucut.log`, `irma_no_flucut.log`).
A sample or step without a timed log is left out.

Times depend on the machine and on its load when the processing ran;
note which machine it was.

## Run

List the samples, one line each, with the directory of its logs (tab
separated, no header; an optional third column gives the directory of
`irma_no_flucut.log` when IRMA on the raw reads was made elsewhere):

    printf 'sample1\tresults/sample1/logs\n' > samples.tsv
    python3 benchmark/run_time/run_times.py samples.tsv \
        run_times.tsv run_times_summary.tsv

`run_times.tsv` has the seconds and peak memory (GB) per sample and step;
`run_times_summary.tsv`, per step, the samples timed, the total hours, the
median, shortest and longest time and the highest peak memory. It needs
pandas.

Tests: `python -m pytest benchmark/run_time`.
