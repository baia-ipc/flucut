# Public Illumina runs for the DIPScan comparison

Seven public paired Illumina runs of influenza on which DIPScan can correct
a consensus (it has reference genomes of H1N1, H3N2 and B/Victoria). They
have no truth. The evaluation that uses them is
`code/studies/dipscan_corrected_consensus`.

| runs | what they are | IRMA runs |
|---|---|---|
| SRR37298962, SRR37299073, SRR37299179, SRR37299327 | the four B/Victoria runs of `dipscan_surveillance_runs`, with the curators' labels and DIPScan's breakpoints (`resources.labels`) | none: the evaluation runs IRMA on the raw reads and on the reads of flucut without the deletion category |
| SRR11445844 (H3N2), SRR9678394 (H1N1), SRR15886377 (H1N1) | runs of other laboratories from `public_runs_non_h5n1` | `irma_before_dir`: IRMA on the untrimmed reads; `irma_after_dir`: IRMA on the reads of flucut's default output, whose reads with an internal deletion are cut at the deletion; both read, not made again |

`after_reads` says which reads the IRMA run of the second arm has.
`samples.tsv` is written by `make_samples.py` (`python make_samples.py >
samples.tsv`); `label` is the name of the sample in the labels.
