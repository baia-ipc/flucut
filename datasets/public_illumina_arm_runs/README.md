# Public Illumina influenza A runs, with the arms of flucut

The 29 paired Illumina runs of influenza A of `public_illumina_a_runs`
(13 H5N1 and 16 of other subtypes). The reads are in
`datasets/public_runs/readsets/`.

`samples.tsv` gives, for each run, the reads and the places of the outputs
the default run of flucut (`-p illumina`) and the IRMA runs wrote
(`processed/flucut-default/`, `processed/IRMA/`). Remake it with
`make_samples.py`, from the root of the data tree.

`dataset.yaml` names the two arms [sample-runner](../../eval-tools/sample-runner/README.md)
runs besides the default: `internal-primers-only` and `deletions-only`
(flucut with one kind of change; IRMA on its reads; the comparison with
IRMA on the raw reads in `analyses/consensus-tables/IRMA-flucut-<arm>/`).
The classifier does not handle paired reads, so the references the codons
are read on are chosen from both read files (`references`) and there is no
internal priming site of the mapping in the tables:

    sample-runner run --steps raw_reads,references,consensus_changes,flucut_internal-primers-only,irma_internal-primers-only,consensus_internal-primers-only,flucut_deletions-only,irma_deletions-only,consensus_deletions-only \
        code/datasets/public_illumina_arm_runs/dataset.yaml results/processing/sample-runner/raw/public_illumina_arm_runs

The joined raw reads are written to the output directory and may be
deleted when the steps are done.

Column `group` of `samples.tsv`: `H5Nx` (any H5 subtype), `Seasonal` (a
human run of subtype H1N1 or H3N2) or `Animal-nonH5` (any other run: a
non-human host and a subtype other than H5; where no host is recorded, a
subtype that does not circulate in people, which is an inference).

