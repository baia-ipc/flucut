# Simulated Illumina reads of circulating influenza A strains

Illumina read pairs of the multisegment RT-PCR of three influenza A genomes
of viruses sequenced in 2025, with the origin of every pair known
(`pairs.tsv.gz`). The genomes of `simulated_illumina_influenza_a` are
mostly old strains and constructs on the A/Puerto Rico/8/1934 backbone;
these three are what is sequenced today. With the same method they show
which markers flucut reads in them
(`code/studies/marker_calls_vs_genome`). Three genomes show where a marker
fails, not how often.

## The genomes

`genomes.tsv` lists them; each has eight segments from the conserved
terminus to the terminus, in `references/simulated_illumina_circulating_strains/genomes/`.

| genome | subtype | source |
|---|---|---|
| `h5n1_2025` | H5N1 | the near genome of `simulated_far_near_genomes` (SRR36760543, Cambodia 2025) |
| `h1n1pdm_2025` | H1N1 | IRMA consensus of the raw reads of SRR37299015 |
| `h3n2_2025` | H3N2 | IRMA consensus of the raw reads of SRR37299323 |

An IRMA consensus covers the coding sequence only (`processed/IRMA/raw/public_runs/<run>/amended_consensus/`).
`make_genomes.py` completes each segment from the built-in reference of
flucut closest to it (the untranslated bases at both ends), sets the
conserved termini (Uni12 at the left end, the Uni13 site at the right end,
as in `primers.yaml`), replaces an N or an ambiguity code of the consensus
by the base of that reference, and checks the genome: eight segments, a
stop-free reading frame of the length of the protein in HA, NA, PB2, M and
NS. `checks.tsv` next to the genomes lists, for each segment, its length,
its longest reading frame, the bases replaced and its identity to the
reference.

## The reads

`read-simulation simulate-illumina` (`eval-tools/read-simulation`; ReSeq
with one thread, the error profile of `references/simulated_illumina/`,
reads of at most 151 bases, seed 1), one directory per sample in
`datasets/simulated_illumina_circulating_strains/readsets/<sample>/`: 18
samples, six per genome.

| factor | samples |
|---|---|
| `base` | 20,000 pairs, 151 bases |
| `depth` | 1,000 and 5,000 pairs, 151 bases (the base sample is the third depth) |
| `read_length` | 75, 100 and 150 bases, 20,000 pairs |

A sample name is `<genome>_n<pairs>_r<read length>`. All three genomes are
series genomes (`series` is `yes`).

## samples.tsv and samples_irma_panel.tsv

Two sheets of the same 18 samples, which share their reads; they differ in
`flucut_options`: `-p illumina` (flucut's built-in references) and
`-p illumina -r references/irma_seed_panel/irma-flu-references.fasta` (the
IRMA seed panel; run it from the root of the data tree, from where flucut
reads that path). `dataset.yaml` points to the first sheet,
`dataset_irma_panel.yaml` to the second. Columns: `sample`, `genome`,
`subtype`, `factor`, `series`, `pairs`, `read_length`, `seed`, `reads_1`,
`reads_2`, `flucut_options`, `truth` (`pairs.tsv.gz`), `genome_path`,
`expected_subtype_ha`, `expected_subtype_na`, and `minor_*` (empty: there
is no mixture). The paths are read from the root of the data tree.

## How it was made

    make_dataset.sh [<data root>]

makes the genomes (`make_genomes.py`, with the Python of the studies
environment, for edlib), writes the two sheets (`make_samples.py`),
simulates the reads that are not yet there (`simulate_samples.py` of
`simulated_illumina_influenza_a`) and writes `readsets.yaml`.
`read-simulation` and `reseq` must be on the PATH.

## Run

    cd <data root>
    code/studies/marker_calls_vs_genome/run.sh \
        code/datasets/simulated_illumina_circulating_strains/dataset.yaml \
        results/studies/marker_calls_vs_genome/simulated_illumina_circulating_strains
    code/studies/marker_calls_vs_genome/run.sh \
        code/datasets/simulated_illumina_circulating_strains/dataset_irma_panel.yaml \
        results/studies/marker_calls_vs_genome/simulated_illumina_circulating_strains_irma_panel
