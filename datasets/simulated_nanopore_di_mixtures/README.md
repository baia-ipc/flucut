# Simulated Nanopore mixtures of full and DI genomes

Reads of whole Nanopore amplicons of one segment, simulated from a full
influenza A genome and from the same genome with an internal deletion (a
DI genome), mixed in known proportions. The truth is known: the full
genome, the deletion, and the bases where the DI genome differs. The
evaluation that uses it is `code/studies/consensus_by_deletion_handling`
(its step `truth`).

## What is taken from DIPScan

The genomes, deletions and substitutions of the DIPScan simulations (Da
Silva et al., PLoS Comput Biol 2026, doi 10.1371/journal.pcbi.1014115),
from DIPScan's analysis repository as published (Zenodo 20511607,
release v0.2, commit 97bdf63), which is in
`literature/dipscan/dipscan_analysis/`; not
its reads, which are fragmented Illumina reads.

- the **full genome**: the consensus each DIPScan simulation started from
  (`simulations/data/consensus/`), with the 12 masked bases of the 5'
  terminus and the 13 of the 3' terminus restored to the conserved
  termini of influenza A (Uni12 and Uni13 sites);
- the **DI genome** (`di`): the same seeded draws as DIPScan's
  `random_dips.py` (a segment among PB2, PB1, PA and a deleted stretch)
  and `random_mutations.py` (1 to 10 substitutions on that segment); they
  give the deletions of `code/datasets/dipscan_simulated_mixtures/deletions.tsv`;
- the **mixtures**: 0 to 90% of the reads from the DI genome, in steps of
  10%.

Only the 10 influenza A genomes are used: the 5 influenza B genomes have
their termini masked as well, and their primers are specific to each
segment, so restoring them would mean inventing sequence.

Added here: each DI genome also exists with a **second, short deletion**
(`di2`: 20 to 35 bases, 30 to 200 bases from the junction, in the longer
flank), as many deletion reads of real samples carry.

## How it was made

```bash
cd datasets/simulated_nanopore_di_mixtures
P=../dipscan_simulated_mixtures
python make_genomes.py \
    $P/publication/dipscan_analysis/pasteur-cnrvir-dipscan_analysis-97bdf63/simulations/data/consensus \
    $P/deletions.tsv genomes
python make_samples.py genomes/genomes.tsv 3000 19 0 10 20 30 40 50 60 70 80 90 \
    > samples.tsv      # then the columns reads_1 and read_truth_path added
./make_reads.sh <flucut repository>/benchmark/simulation python 4
```

`make_reads.sh` simulates with `benchmark/simulation/simulate.py` of
flucut the whole amplicons of the segment with the deletion, with the
Uni12 and Uni13 primers (`--first-site`): the reads of the full genome
and those of the DI genome apart, each with its own seed, then mixes them
(`mix_reads.py`). The read errors are the simulator's (substitutions,
insertions and deletions at a rate drawn for each read, mean 4%), with
random flanking bases and some reads broken or starting inside a primer:
modelling choices, not measured properties of a run. The reads were made
on 28 Nov 2026 with the simulator of flucut commit 1e359860; that of
commit 492d92c2 gives the same reads and truth, byte for byte (checked on
sample `202503268_50_di2`).

## Files

| path | what it is |
|---|---|
| `dataset.yaml` | the dataset file |
| `samples.tsv` | one row per sample |
| `genomes/<id>.full.fasta` | the full genome (the truth), 8 segments |
| `genomes/<id>.di.fasta`, `<id>.di2.fasta` | the DI genome, without and with the second deletion |
| `genomes/genomes.tsv` | per genome: segment, deleted stretch, second deletion (1-based, inclusive, on the full segment), substitutions (position, base of the full genome, base of the DI genome) |
| `reads/<sample>.fastq.gz` | the reads |
| `read_truth/<sample>.tsv.gz` | where each read comes from, written by `mix_reads.py` |
| `make_genomes.py`, `make_samples.py`, `make_reads.sh` | the scripts that made them |

## samples.tsv

| column | meaning |
|---|---|
| `sample` | `<genome>_<mixture>_<variant>` |
| `genome` | the DIPScan genome |
| `mixture` | % of the reads from the DI genome |
| `variant` | `none` (no DI read), `di` or `di2` |
| `segment` | the number of the segment with the deletion |
| `reads_full`, `reads_di` | reads simulated from each genome |
| `seed` | the seed of the sample (from 19 and its name); the DI reads use seed + 1 |
| `reads_1`, `read_truth_path` | the files |

A subset of the samples is a dataset of its own: copy `dataset.yaml`,
keep the header and the rows wanted of `samples.tsv`, and write the
paths of `genomes/`, `reads/` and `read_truth/` as absolute paths (or
relative to the new dataset file).
