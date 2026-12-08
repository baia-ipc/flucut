# Simulated Illumina samples with an internal deletion

The 110 samples of `dipscan_simulated_mixtures` (subset `simulated_1pc`,
50,000 read pairs each) whose genomes have their deletion given on the
reference genome of DIPScan: 11 genomes (8 influenza A, 3 B/Victoria) x
10 mixtures. The reads are those of `dipscan_simulated_mixtures` (see its
README); this dataset adds the truth, so that a consensus can be scored.
The evaluation that uses it is `code/studies/dipscan_corrected_consensus`.

| file | what it is |
|---|---|
| `dataset.yaml` | the dataset file |
| `samples.tsv` | one row per sample: genome, subtype, `mixture` (% of the reads from the genome with the deletion), reads, DIPScan's reference genome; written by `make_samples.py` |
| `make_samples.py` | writes `samples.tsv` from `../dipscan_simulated_mixtures` |
| `make_truth.py` | writes the truth, in the data tree under `references/simulated_illumina_deletions/truth/` |

## The truth

`<genome>.full.fasta` is the genome the reads were simulated from, and
`genomes.tsv` gives, per genome, the segment with the deletion, the
deleted stretch (1-based, inclusive, on the full segment) and the
substitutions that only the genome with the deletion carries (position,
base of the full genome, base of the genome with the deletion).

The influenza A genomes are those of `../simulated_nanopore_di_mixtures`
(its README tells how they were made). The three B/Victoria genomes are
not there: they are made by `make_truth.py` from the consensus the DIPScan
simulations started from, with the same seeded draws of the deletion and
substitutions. The 12 bases of the 5' end and the 13 of the 3' end of
these consensus sequences are masked and stay masked; the reads have no
primers, and scoring leaves these bases out.

```bash
cd code/datasets/simulated_illumina_deletions
R=<data root>
python make_samples.py > samples.tsv
python make_truth.py $R/references/simulated_nanopore_di_mixtures/genomes \
    $R/literature/dipscan/dipscan_analysis/pasteur-cnrvir-dipscan_analysis-97bdf63/simulations/data/consensus \
    $R/references/simulated_illumina_deletions/truth
```
