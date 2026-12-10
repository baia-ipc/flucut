# Real runs with the consensus after flucut and IRMA as genome

The 104 Nanopore samples of the laboratory (`inhouse_nanopore`) and the 29
public paired Illumina runs of influenza A (`public_illumina_arm_runs`), each
with the consensus that IRMA assembled from the reads flucut trimmed. It lets
the study `marker_calls_vs_genome` compare the markers flucut reads on the
reads with the markers read from this consensus, which is taken as the true
value of the sample. The samples are examples, not a sample of the sequence
archives.

| group (`factor`) | samples | flucut run |
|---|---|---|
| `nanopore` | the 104 samples of `inhouse_nanopore` | the earlier run of the untrimmed reads (`flucut_dir` of its sheet), linked by the study |
| `illumina` | the 29 runs of `public_illumina_arm_runs` | run by the study on the downloaded reads (`-p illumina`) |

## Make the table

From this directory, once flucut and IRMA have finished on the samples:

    python make_samples.py

It writes `samples.tsv` and, for each sample, the concatenation of the eight
amended consensus segments to
`references/real_runs_consensus_after_flucut/consensus/<sample>.fasta`
(header `<sample> segment N`; a `/` in the sample name becomes `_` in the file
name). A sample without an IRMA assembly is left out and named on standard
error, as is one with fewer than eight segments, which stays in the table.

## Columns

| column | meaning |
|---|---|
| `sample`, `genome` | the sample (run and barcode) or the SRA run |
| `factor` | `nanopore` or `illumina` |
| `subtype` | the subtype IRMA names for the HA and the NA |
| `pairs`, `read_length` | reads of the input of flucut (read pairs for Illumina) and their median length (Nanopore) or the length of the first read (Illumina) |
| `reads_1`, `reads_2` | the reads |
| `flucut_options` | `-p illumina` for the Illumina runs |
| `flucut_dir` | the earlier flucut run, for the Nanopore samples |
| `genome_path` | the consensus FASTA |
| `expected_subtype_ha`, `expected_subtype_na` | HA and NA subtype of the IRMA files (not used by the figures) |
