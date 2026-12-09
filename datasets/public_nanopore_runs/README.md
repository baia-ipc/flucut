# Public Nanopore influenza A runs

46 public Nanopore runs of influenza A: the 42 runs of
`public_nanopore_a_runs` and the 4 H7 runs of `h7_nanopore_runs` (32
H5N1, 1 H5N5, 6 H7 and 7 of other subtypes). The reads are in
`datasets/public_runs/readsets/`.

`samples.tsv` gives, for each run, the reads and the places of the
outputs the default run of flucut and the IRMA runs wrote
(`processed/flucut-default/`, `processed/IRMA/`) and of the classifier
(`analyses/amplicon-classifier/`). Remake it with `make_samples.py`.

`dataset.yaml` names the two arms [sample-runner](../../eval-tools/sample-runner/README.md)
runs besides the default: `internal-primers-only` and `deletions-only`
(flucut with one kind of change; IRMA on its reads; the comparison with
IRMA on the raw reads in `analyses/consensus-tables/IRMA-flucut-<arm>/`):

    sample-runner run --steps flucut_internal-primers-only,irma_internal-primers-only,consensus_internal-primers-only \
        code/datasets/public_nanopore_runs/dataset.yaml results/processing/sample-runner/raw/public_nanopore_runs

Column `group` of `samples.tsv`: `H5Nx` (any H5 subtype), `Seasonal` (a
human run of subtype H1N1 or H3N2) or `Animal-nonH5` (any other run: a
non-human host and a subtype other than H5; where no host is recorded, a
subtype that does not circulate in people, which is an inference).

