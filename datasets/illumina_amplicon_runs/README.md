# Illumina runs of tailed amplicons

Five public Illumina runs whose reads carry primers at some of their
starts, of influenza A and B. Used by `code/studies/primer_error_allowance`
to choose how many errors flucut allows in a primer on Illumina reads.

| run | subtype | what it is |
|---|---|---|
| SRR37298962, SRR37299073, SRR37299179, SRR37299327 | B/Victoria | the runs of `datasets/dipscan_surveillance_runs` (paired NextSeq 500 reads of fragmented amplicons; about 0.15% of the reads start at a segment terminus) |
| SRR34913296 | H5N1 | A/cattle/CA/25-020784-009-original/2025, NextSeq 2000, downloaded by the trimmer benchmark on 2026-11-27 |

The reads stay where they were downloaded:
`datasets/public_runs/readsets/` and
`public_sequencing_runs/readsets/SRR34913296/`. `samples.tsv` gives per run
the subtype, the BioProject (`-` where not recorded), the platform, the
options of flucut (`-p illumina`) and the reads.

`flucut_dir` is what flucut wrote with its default options, and
`irma_untrimmed_dir` and `irma_dir` are IRMA on the untrimmed reads and on
the reads flucut wrote (made by
`datasets/public_protocol_runs/processing/`).
