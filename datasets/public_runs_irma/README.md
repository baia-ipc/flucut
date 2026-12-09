# Public runs with IRMA on untrimmed and trimmed reads

82 public runs, each assembled by IRMA 1.4.0 twice: from the reads as
downloaded and from the reads flucut wrote. They are the runs of the
sheets below that have both IRMA runs; the consensus sequences of both
arms are those the classifiers of `code/studies/classifier_calls` read.
The same runs are the input of `code/datasets/public_runs_consensus_changes`.

| sheet | runs | what |
|---|---|---|
| `public_protocol_runs` | 48 | influenza A, known primer protocol (`protocol` as in the sheet) |
| `public_runs_non_h5n1` | 22 | subtypes other than H5N1 (19 influenza A, 3 influenza B); protocol `-` |
| `public_h5nx_runs` | 3 | H5N1, Nanopore, universal influenza A primers |
| `h7_nanopore_runs` | 4 | H7, Nanopore; protocol `-` |
| `illumina_amplicon_runs` | 5 | Illumina: one H5N1 and four influenza B (B/Victoria); protocol `-` |

49 runs are Nanopore and 33 Illumina; 75 are influenza A and 7 influenza
B. IRMA's module is FLU-minion for the Nanopore runs and FLU for the
Illumina runs. The runs are described in the README of each sheet.
Nothing is copied here: the tables point into
`processed/IRMA/raw/public_runs/` and
`processed/IRMA/flucut-default/public_runs/`.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample`, `run` | the SRA run |
| `platform`, `project` | `nanopore` or `illumina`; the BioProject |
| `protocol` | the primers or protocol, as the sheet of the run names it (`universal`, `MBTuni`, `Opti`, ...); `-` where the sheet does not state it |
| `irma_untrimmed_dir` | IRMA on the untrimmed reads |
| `irma_dir` | IRMA on the reads written by flucut |

## flucut_builds.tsv

The flucut build that wrote the reads of each run, from its
`flucut_summary.json` (`python3 flucut_builds.py <data root>`): the
executable, its version, the date of the run and, where the build is
stored with its commit, the commit. The runs come from several builds:
flucut 0.1 at commit 492d92c2 (51 runs, 2026-11-29), at commit d26b9b1f
(18 runs, 2026-11-27 and 2026-12-08), and the development build of
flucut 0.7 of 2026-12-07 (13 runs; its executable has been rebuilt, so the
commit is not recorded).

## Tools

| name | what |
|---|---|
| `nextclade_dataset` | Nextclade's H5 HA dataset (`tools/nextclade_datasets/`) |
| `vadr_models` | VADR's influenza models 1.6.3-2 (`tools/vadr_models/`) |
