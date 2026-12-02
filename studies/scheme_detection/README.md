# Scheme detection

flucut can choose the primer scheme of influenza A from the reads
(`-s auto`): it counts, at each end of the first reads, which primer tail
sits directly in front of the conserved terminus, and takes the built-in
scheme with those tails (manual, *The primers*). This evaluation runs
`-s auto` on every sample of a dataset whose protocol is known and
compares the scheme chosen with the scheme of the protocol.

## Run

```bash
code/studies/scheme_detection/run.sh \
    code/datasets/public_protocol_runs/dataset.yaml \
    results/studies/scheme_detection/public_protocol_runs
```

| step | what it does |
|---|---|
| `run` | flucut `-s auto` on every sample (with the sample's `flucut_options`); only the summary and the log are kept, in `work/flucut/<sample>/` |
| `choice` | `results/choice.tsv` and `results/choice_by_protocol.tsv` |
| `timing` | not run by default; run it alone on a quiet machine. For each file of `settings.yaml` (`timing.files`): `results/timing_choice.tsv`, the processor time of the choice as `flucut -D` reports it, on the first 20,000 reads with `-j 1 -r off`, seven times; `results/timing_runs.tsv`, the whole file with `-s auto` and with the scheme it chose given, five pairs in alternating order, `-j 4`; `results/timing_machine.tsv`, the machine, the load and the flucut build |

The timing, after the other steps:

```bash
code/studies/scheme_detection/run.sh \
    code/datasets/public_protocol_runs/dataset.yaml \
    results/studies/scheme_detection/public_protocol_runs timing
```

The flucut program is `bin/flucut` of the repository, or `FLUCUT`.
`THREADS` (per flucut run) and `JOBS` (runs at once) set the parallelism.

## What the dataset must give

| column | |
|---|---|
| `sample`, `reads_1` | required; `reads_2` for the second reads of a pair |
| `primer_scheme` | required: the scheme of influenza A of the protocol as flucut names it (`mbt`, `opti`, `uni-inf`, ...); `untailed` where the primers carry no tail; `none` where the protocol has no universal primer (random cDNA), so that no scheme can be chosen; `-` where it is not known |
| `protocol` | the protocol: the rows are sorted and summed by it |
| `platform` | copied into the table |
| `flucut_options` | options added to `-s auto` for that sample (e.g. `-p illumina`) |

## Results

`choice.tsv`, one row per sample: the scheme expected and the one chosen,
flucut's outcome (`chosen`; `untailed`: termini found but no tail in front
of them, so the default scheme is kept; `not_found`: too few read ends with
a terminus to decide), the reads the choice was made on, whether it is
correct, and for each end its state, the read ends with a terminus and the
two most frequent tails in front of them with their counts and shares.

`correct` is `yes` when the scheme chosen is the expected one (for
`untailed`: when the reads are found untailed; for `none`: when no scheme
could be chosen for want of termini), `no` otherwise, and `-` where the
expected scheme is not known.

`choice_by_protocol.tsv`: the samples of each protocol by scheme chosen
and outcome, and how many are correct, wrong or not known.

The share of a tail is counted over the read ends that carry the conserved
terminus, not over all reads: only a fragment starting at an amplicon end
has one, which matters on Illumina runs. The tail must be directly in
front of the terminus.

Tests: `make test` in `code/studies`.
