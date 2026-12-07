# Simulated Illumina reads of influenza A

Illumina read pairs of the multisegment RT-PCR of 33 influenza A genomes,
with the origin of every pair known (`pairs.tsv.gz`). They show where
flucut stops calling the subtype and the markers correctly on Illumina
reads (`code/studies/marker_calls_vs_genome`).

## The genomes

- 17 natural genomes absent from flucut's reference set: those of
  `simulated_mixed_strains` (`genomes.tsv` there), as downloaded to
  `references/simulated_mixed_strains/genomes/`.
- 16 constructed genomes covering H1 to H16 and N1 to N9: the HA of one
  subtype and the NA of one subtype with the six other segments of
  A/Puerto Rico/8/1934, in `references/subtype_panel_genomes/` (table:
  `code/benchmark/reference_choice/subtype_panel_genomes.tsv`). They are
  named `panel_<label>` here, for example `panel_h3n3`.

## The reads

`read-simulation simulate-illumina` (`eval-tools/read-simulation`; ReSeq
with one thread, the error profile of `references/simulated_illumina/`,
reads of at most 151 bases, fixed seeds), one directory per sample in
`datasets/simulated_illumina_influenza_a/readsets/<sample>/`: 57 samples.

| factor | samples |
|---|---|
| `base` | the 33 genomes, 20,000 pairs, 151 bases |
| `depth` | `pr8_h1n1` (H1N1), `ny04_h3n2` (H3N2) and `vn12_h5n1` (H5N1) at 1,000 and 5,000 pairs (the base sample is the third depth) |
| `read_length` | the same three genomes at 75, 100 and 150 bases, 20,000 pairs |
| `mixture` | `pr8_h1n1` with `ny04_h3n2`, `vn12_h5n1` with `km17_h7n9`, `cl14_h1n2` with `nl11_h7n7`: the second genome at 50, 10 and 1% of 20,000 pairs |

The three series genomes differ at several markers (for example the
cleavage site of `vn12_h5n1` is polybasic). A mixture is made from two
simulations of the share of each genome (the second with seed + 1000),
whose pairs are put together in random order by `mix_pairs.py`; its
`pairs.tsv.gz` has a last column, `source` (major or minor). A sample name
is `<genome>_n<pairs>_r<read length>`, a mixture
`mix_<major>_<minor>_<share of the minor, %>`.

Only about 1.5% of the pairs hold a primer: the fragments are cut at random
from the amplicons, as tagmentation does.

## samples.tsv

`sample`, `genome`, `subtype`, `factor`, `series` (yes for the three series
genomes), `pairs`, `read_length`, `seed`, `reads_1`, `reads_2`,
`flucut_options` (`-p illumina`), `truth` (`pairs.tsv.gz`), `genome_path`
(the FASTA of the genome), `expected_subtype_ha`, `expected_subtype_na`
and, for a mixture, `minor_genome`, `minor_subtype`, `minor_genome_path`
and `minor_fraction`. The paths are read from the root of the data tree.

## How it was made

    make_dataset.sh [<data root>]

writes `samples.tsv` (`make_samples.py`), simulates the reads that are not
yet there (`simulate_samples.py`) and writes `readsets.yaml`. `read-simulation`
and `reseq` must be on the PATH.
