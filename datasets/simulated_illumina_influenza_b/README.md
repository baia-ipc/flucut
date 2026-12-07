# Simulated Illumina reads of influenza B

Illumina read pairs of the multisegment RT-PCR of three influenza B
genomes, with the origin of every pair known (`pairs.tsv.gz`). They show
where flucut stops naming the type and reading the cleavage site correctly
on Illumina reads (`code/studies/marker_calls_vs_genome`). The markers of
`metadata/markers.yaml` are those of influenza A and are not placeable in
these genomes.

## The genomes

The three genomes of `simulated_influenza_b` (`genomes.tsv` there; in
`references/simulated_influenza_b/genomes/`): B/Brisbane/60/2008
(Victoria), B/USA/13/2017 (Yamagata) and B/Great Lakes/1739/1954 (before
the two lineages diverged).

## The reads

`read-simulation simulate-illumina --virus b` (`eval-tools/read-simulation`;
ReSeq with one thread, the error profile of `references/simulated_illumina/`,
reads of at most 151 bases, fixed seeds), one directory per sample in
`datasets/simulated_illumina_influenza_b/readsets/<sample>/`: 8 samples.

| factor | samples |
|---|---|
| `base` | the 3 genomes, 20,000 pairs, 151 bases |
| `depth` | `b_brisbane_60_2008` at 1,000 and 5,000 pairs (the base sample is the third depth) |
| `read_length` | `b_brisbane_60_2008` at 75, 100 and 150 bases, 20,000 pairs |

A sample name is `<genome>_n<pairs>_r<read length>`. flucut names an
influenza B sample `B`, with no lineage: `expected_subtype_ha` and
`expected_subtype_na` are `B`; `subtype` gives the lineage.

## samples.tsv

The columns are those of `simulated_illumina_influenza_a`: `sample`,
`genome`, `subtype`, `factor`, `series`, `pairs`, `read_length`, `seed`,
`reads_1`, `reads_2`, `flucut_options` (`-p illumina`), `truth`
(`pairs.tsv.gz`), `genome_path`, `expected_subtype_ha`,
`expected_subtype_na`, and the four columns of the mixtures
(`minor_genome`, `minor_subtype`, `minor_genome_path`, `minor_fraction`),
empty here. The paths are read from the root of the data tree.

## How it was made

    make_dataset.sh [<data root>]

writes `samples.tsv` (`make_samples.py`), simulates the reads that are not
yet there (with `simulate_samples.py` of `simulated_illumina_influenza_a`)
and writes `readsets.yaml`. `read-simulation` and `reseq` must be on the
PATH.
