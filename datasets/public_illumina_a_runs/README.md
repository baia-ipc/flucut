# Public Illumina influenza A runs with the IRMA consensus as genome

Paired Illumina runs of influenza A from other laboratories, each with the
consensus that IRMA assembled from its untrimmed reads as the genome of the
run. It lets the study `marker_calls_vs_genome` compare the markers flucut
calls on the reads with the markers read from the consensus of the same run.
The result is an agreement of two ways of reading one sample, not a truth.
The runs are examples, not a sample of the sequence archives.

| group (`factor`) | runs |
|---|---|
| `h5n1` | the 12 Illumina runs of `public_protocol_runs` |
| `other` | the 7 older Illumina runs and the 9 runs of PRJNA1426172 (H1N1 and H3N2) of `public_runs_non_h5n1`, and SRR34913296 |

## Make the table

From this directory, once IRMA has finished on the runs
(`processed/IRMA/raw/public_runs/<run>/tables` exists):

    python make_samples.py

It writes `samples.tsv` and, for each run, the concatenation of the eight
amended consensus segments to
`references/public_illumina_a_runs/consensus/<run>.fasta` (header
`<run> segment N`). A run without an IRMA assembly is left out and named on
standard error. The expected HA and NA subtype of a run is the one IRMA names
(`A_HA_H5.fasta`, `A_NA_N1.fasta`).

## Columns

| column | meaning |
|---|---|
| `sample`, `genome` | the SRA run |
| `factor` | `h5n1` or `other` |
| `subtype` | the subtype IRMA names |
| `pairs`, `read_length` | read pairs of the run and length of its first read |
| `reads_1`, `reads_2` | the downloaded reads |
| `flucut_options` | `-p illumina` |
| `genome_path` | the consensus FASTA |
| `expected_subtype_ha`, `expected_subtype_na` | HA and NA subtype of the IRMA files |
| `project` | the BioProject |
| `series`, `minor_*` | not used (empty or `no`) |

## Use

    code/studies/marker_calls_vs_genome/run.sh \
        code/datasets/public_illumina_a_runs/dataset.yaml \
        results/studies/marker_calls_vs_genome/public_illumina_a_runs

The study gives `results/marker_calls.tsv` (per run and marker). To count,
per group and marker, the runs in which flucut agrees with the consensus,
differs, or has the marker in only one of the two, and to see what the
consensus has at each disagreement, run from the root of the data tree:

    OUT=results/studies/marker_calls_vs_genome/public_illumina_a_runs
    python code/studies/marker_calls_vs_genome/scripts/agreement.py $OUT/results \
        $(awk -F'\t' 'NR>1 {print $1"="$11}' $OUT/work/dataset_samples.tsv)

It writes `agreement_by_marker.tsv` and `disagreements.tsv` to
`$OUT/results`. This is an agreement of two readings of one sample, not a
truth.
