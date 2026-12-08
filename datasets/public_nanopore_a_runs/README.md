# Public Nanopore influenza A runs

42 public Nanopore runs of influenza A (the Nanopore rows of
`public_protocol_runs`, `public_runs_non_h5n1` and `public_h5n1_runs`
whose IRMA assembly has all eight segments and names an HA and an NA
subtype). The reads are in `datasets/public_runs/readsets/`.

The genome of a run is the amended consensus of its eight segments that
IRMA assembled from the untrimmed reads, written to
`references/public_nanopore_a_runs/consensus/<run>.fasta` (header
`<run> segment N`). The expected subtype is the one IRMA names for the HA
and the NA (the files `A_HA_H5.fasta`, `A_NA_N1.fasta`). Both are two ways
of reading the same reads, not a truth.

`samples.tsv`: `sample`, `genome`, `subtype`, `platform`, `project`,
`reads_1`, `flucut_options`, `genome_path`, `expected_subtype_ha`,
`expected_subtype_na`.

Remake the sheet and the genomes with `make_samples.py` (needs the IRMA
output in `processed/IRMA/raw/public_runs/`).
