# Two genomes, far from and near flucut's references, for simulated reads

The dataset of the trimmer benchmark (`code/benchmark/trimmers/`): two
influenza A genomes and the six sets of reads simulated from them. The
reads themselves are not here: the benchmark simulates them with its
seeds (`read-simulation simulate`), so a set is a design, not a file of
reads.

| file | what it holds |
|---|---|
| `dataset.yaml` | the dataset file: the sets, the genome table, and the programs of this machine the benchmark runs (IRMA, its IRMA-core, dorado) |
| `samples.tsv` | one row per set of reads: `sample` (the set), `genome`, `genome_path`, `kind` (`flanks`, `barcoded`, `plain`), `simulate_options` |
| `genomes.tsv` | the genomes: `label`, `source`, `caption` (the words naming it in the table captions), `description` |
| `make_genomes.sh` | makes the two genomes, in the data tree |

The genomes are in the data tree, in
`references/simulated_far_near_genomes/`: `far/` holds `genome.fasta` and the date it was downloaded; `near/` holds
`genome.fasta`, the trimmings and IRMA runs it was read from, and
`check.tsv`.

## The genomes

- **far**: A/Puerto Rico/8/1934 (H1N1), segments 1-3 and 5-8 (RefSeq
  NC_002016.1 to NC_002023.1 without NC_002017.1), with the HA of
  A/chicken/Cambodia/X0815302/2013 (H5N1, KF918483.1); downloaded by
  `eval-tools/read-simulation/make-genome.sh` on 2026-11-28. A constructed
  genome, far from the built-in references in several segments.
- **near**: an H5N1 virus of Cambodia sequenced in 2025 (SRA SRR36760543,
  BioProject PRJNA1400594). Recent GenBank records rarely reach the
  conserved termini (of 3000 H5N1 HA records of 2024-2026, one did:
  `read-simulation find-genomes`), so the genome is read from the run
  (`eval-tools/read-simulation/genome-from-run.sh`): its reads trimmed
  by cutadapt are assembled by IRMA 1.4.0 with the reference
  elongation, and the conserved termini are added. The same run trimmed
  by flucut 2985bd15 is assembled the same way as a check
  (`near/check.tsv`: the bases of the flucut consensus before and
  after the cutadapt one, and the differences between them). The reads
  are in `datasets/public_runs/readsets/SRR36760543/` of the data tree
  (md5 in `genomes.tsv`).

Both HA carry the Uni12-like internal priming site with two mismatches
(the codon ATA of the template, AAA of the primer). How close each
segment is to the built-in references is measured by the benchmark
(`results/genome_identity.tsv` of a run).

## The sets of reads

Each genome with three kinds of reads, the options of
`read-simulation simulate`:

| kind | options | the reads |
|---|---|---|
| `flanks` | (the defaults) | 0-40 random bases at each read end, standing for adapter and barcode remnants |
| `barcoded` | `--barcodes 4` | the native barcoding adapters outside the primers, then the random bases |
| `plain` | `--flank-max 0` | no flanking bases: the reads begin with the primer, as after the removal of adapters |

## The programs

`dataset.yaml` names, under `tools:`, IRMA 1.4.0 (FLU-minion) with its
IRMA-core 0.11.0 (the installation of the laboratory, in another
account), and dorado 2.1.2 (`tools/dorado-2.1.2-linux-x64/` of the
project, the release archive of Oxford Nanopore). On another machine,
change these paths.
