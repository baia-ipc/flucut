# Public runs with IRMA on untrimmed and trimmed reads

Nine public influenza A runs, each assembled by IRMA 1.4.0 twice: from
the reads as downloaded and from the reads flucut wrote. They are the
runs of `code/datasets/public_runs/` that have both IRMA runs; the
consensus sequences of both arms are those the classifiers read
(`results/studies/classifier_calls/public_runs_irma/README.md`).

- **SRR36760506, SRR36760520, SRR36760543** (PRJNA1400594, Nanopore,
  universal influenza A primers) and **SRR34913296** (PRJNA1102327,
  Illumina, primers not on record): the public runs of the trimmer
  benchmark, trimmed with flucut d26b9b1 on 2026-11-27.
- **SRR37040743, SRR37040744, SRR37040746, SRR37040752, SRR37040753**
  (PRJNA1416438, Nanopore, MBTuni primers): five of the runs of known
  protocol (`datasets/public_protocol_runs`), trimmed with flucut with
  no options, with flucut f7cd017 on 2026-11-28.

IRMA's module is FLU-minion for the Nanopore runs and FLU for the
Illumina run. The runs and their choice are described in
`code/datasets/public_protocol_runs/selection/README.md`. Nothing is
copied here: the tables point into `processed/IRMA/raw/public_runs/`
and `processed/IRMA/flucut-default/public_runs/`. Other runs of
`code/datasets/public_runs/` with both IRMA runs can be added as rows.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample`, `run` | the SRA run |
| `platform`, `project` | `nanopore` or `illumina`; the BioProject |
| `protocol` | the primers: `universal` (universal influenza A primers), `MBTuni`; `-` where the deposit does not state them |
| `irma_untrimmed_dir` | IRMA on the untrimmed reads |
| `irma_dir` | IRMA on the reads written by flucut |

## Tools

| name | what |
|---|---|
| `nextclade_dataset` | Nextclade's H5 HA dataset (`tools/nextclade_datasets/`) |
| `vadr_models` | VADR's influenza models 1.6.3-2 (`tools/vadr_models/`) |
