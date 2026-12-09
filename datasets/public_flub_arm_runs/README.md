# public_flub_arm_runs

Seven public runs of influenza B: three Nanopore runs (human; Japan 2018,
USA 2025, United Kingdom 2022) and four Illumina paired runs of B/Victoria
(BioProject PRJNA1426172). The reads are in `datasets/public_runs/`; their
flucut and IRMA runs are in `processed/` (the places are in `samples.tsv`).

`samples.tsv` is written by `make_samples.py`; the influenza B records
choose-references picks the references from are written by
`make_references.py` (both run from the root of the data tree).

The classifier of amplicon-classifier does not handle influenza B: the
references of each run are chosen from its reads (`pipeline:
references_from_reads`), so no internal priming site is known and the
column `cause` of the tables of changes is empty. The residues are numbered
on the closest record of the influenza B set.

Run the two arms (see `eval-tools/sample-runner/docs/dataset.md`):

    sample-runner run code/datasets/public_flub_arm_runs/dataset.yaml \
        results/processing/sample-runner/raw/public_flub_arm_runs \
        --steps raw_reads,flucut_internal-primers-only,irma_internal-primers-only,\
    consensus_internal-primers-only,flucut_deletions-only,irma_deletions-only,\
    consensus_deletions-only,references,consensus_changes

Column `group` of `samples.tsv`: `Nanopore-FluB` or `Illumina-FluB`.
