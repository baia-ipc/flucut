# Simulated mixes of two strains

Samples of influenza A whose reads are simulated by the evaluation
(`code/studies/subtype_reads`), from 17 complete genomes that are not in
flucut's reference set: each genome alone, and mixes of two of them
with the second (minor) strain at 50, 10, 5, 2 and 1% of the reads. The
second HA and NA subtype of every sample is known from the genomes. The
reads are not stored: a row of `samples.tsv` says how to simulate them
(about 70 GB if they were kept).

## Files

| file | content |
|---|---|
| `dataset.yaml` | the dataset file |
| `samples.tsv` | 1488 samples: four series of 372 |
| `genomes.tsv` | the 17 genomes: `genome` (name), `subtype`, `strain`, `accessions` (segments 1 to 8), `fasta` (the file, relative to the resource `genome_fastas`), `why` it was chosen |
| `references/simulated_mixed_strains/genomes/` | the genomes (eight segments, each with both conserved termini), in the data tree: the resource `genome_fastas` is `references/simulated_mixed_strains`, the directory the `fasta` column is relative to |
| `references/simulated_mixed_strains/segment_references/flu-a-references-v3.fasta` | the reference set flucut is given (`-r`): its built-in influenza A set of November 2026, 136 records, four per HA and NA subtype (md5 `7ec2891b7e1b6c9e1ed1dc2e3a293780`), in the data tree |
| `make_samples.py` | writes `samples.tsv`: the design below |

## The design

Each series has the 17 genomes alone and 9 pairs at 5 minor shares, at
mean error rates of 4, 8 and 12% and with two seeds: 102 samples of one
strain and 270 mixes. Eight pairs are of different HA subtypes (seven
of them also of different NA subtypes); one is two H5N1 of one clade.

| `series` | reads per segment | |
|---|---|---|
| `reads_800` | 100 | a small sample |
| `reads_3200` | 400 | more reads than flucut counts for the subtypes |
| `reads_32000` | 4000 | a deep sample |
| `reads_32000_scarce_na` | 4000, 40 of the NA | the NA has too few votes in the first reads, so flucut counts more |

`samples.tsv` columns: `sample` (`<series>/<major>_<minor>_<share>_<error
rate>_<seed>`), `series`, `genome`, `minor_genome` (empty: one strain),
`minor_share`, `error_rate`, `seed`, `minor_seed` (seed + 1000),
`mix_seed` (the CRC-32 of the name within the series: each mix has its
own read order), `reads_per_segment`, `na_reads`, `flucut_options`
(`--chimeras keep`: a read holding several amplicons is kept whole).

## Where it comes from

The genomes are those of
`code/benchmark/reference_choice/reference_choice_genomes.tsv` (why each
was chosen is in `genomes.tsv`), downloaded from NCBI on 2026-11-27
with

    read-simulation make-genome-set \
        code/benchmark/reference_choice/reference_choice_genomes.tsv genomes

The reads of a sample are simulated by `read-simulation simulate`
(`--shuffle --first-site`) and a mix is joined by `read-simulation mix`
(see `code/studies/subtype_reads`).
These are modelling choices: one or two viruses per sample, no
contamination and no barcode crosstalk.
