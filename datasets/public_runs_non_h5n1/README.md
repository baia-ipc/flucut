# Public runs that are not H5N1

Runs of other laboratories for the subtypes that the H5N1 runs do not
cover. The reads are in `datasets/public_runs/`, the subtype is the one
flucut names from the first reads (it agrees with the metadata of each
run), and the primer scheme is the one flucut finds in them (untailed
Uni12 and Uni13).

Processing, from the root of the data tree, with the IRMA 1.4.0
executable in `$IRMA` and the flucut build in `$FLUCUT`:

    IRMA_JOBS=2 NSLOTS=2 code/datasets/public_protocol_runs/processing/irma_untrimmed.sh code/datasets/public_runs_non_h5n1/samples.tsv
    IRMA_JOBS=2 NSLOTS=2 code/datasets/public_protocol_runs/processing/flucut_irma.sh code/datasets/public_runs_non_h5n1/samples.tsv

| column | meaning |
|---|---|
| `sample`, `run` | the SRA run |
| `platform`, `project` | `nanopore` or `illumina`; the BioProject |
| `subtype`, `source` | the subtype and where the sample comes from |
| `reads_1`, `reads_2` | the downloaded reads |
| `flucut_dir` | what flucut wrote |
| `irma_untrimmed_dir`, `irma_dir` | IRMA on the untrimmed reads and on the reads flucut wrote |
