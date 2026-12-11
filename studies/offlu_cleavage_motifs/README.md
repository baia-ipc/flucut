# OFFLU cleavage-site motifs

OFFLU keeps a table of the haemagglutinin cleavage-site motifs reported
for H5 and H7 viruses (*Influenza A Cleavage Sites*, version 4 January
2022). The WOAH Manual takes a motif identical to a reported high
pathogenicity motif as the genotypic standard for HPAI. flucut compares
the motif the reads carry with the table (`docs/manual/cleavage_site.rst`,
*The list of OFFLU*). This evaluation measures what that comparison says,
in three parts.

| part | script | what it answers |
|---|---|---|
| reference sequences | `scripts/panel_listing.py` | which of the H5 and H7 reference sequences of `references/ha_reference_panels` carry a listed motif |
| reads of real runs | `run.sh` | what flucut reports for the samples of a dataset |
| site length | `run_capacity.sh` | how long a site is read whole, and with what error, at several error rates |

The table is `metadata/cleavage_motifs.yaml`. It was read from the table
of OFFLU by `scripts/make_motifs_yaml.py` (the PDF of the table is not
part of the repository, see the terms of use of WOAH), and each of its
rows is a motif with its subtype, phenotype, table and source.

## Reference sequences

    PYTHONPATH=code/studies/lib:code/studies/offlu_cleavage_motifs/scripts \
      python panel_listing.py metadata/cleavage_motifs.yaml \
        references/ha_reference_panels/panels <out dir>

For every H5 and H7 record the 20 residues before the fusion peptide are
looked up in the table as flucut does (the longest listed motif they end
with). `panel_listing.tsv` has one row per record and
`panel_listing_summary.tsv` the records by panel and status.

## Real runs

    code/studies/offlu_cleavage_motifs/run.sh <dataset.yaml> <output dir>

The dataset gives `sample` and `reads_1` (and optionally `reads_2` and
`flucut_options`), as for the other evaluations. flucut must be a build
with the list (`FLUCUT=...`). `results/listing.tsv` has one row per
sample: the site of the verdict, the 20 residues, their support, the
status and the listed motif; `results/listing_summary.tsv` counts the
samples by status and subtype.

## Site length

    code/studies/offlu_cleavage_motifs/run_capacity.sh \
      <genome.fasta> <output dir>

A genome of influenza A (the one of `datasets/simulated_error_rates`) is
made once for each listed motif, with the cleavage site of its
haemagglutinin replaced by that motif, and once for the low pathogenic H5
site lengthened by 0 to 16 residues of a basic run. Reads are simulated
from each (`eval-tools/read-simulation`), flucut reads them, and
`results/capacity.tsv` puts what it read at the eight residues of the
verdict and at the twenty of the comparison beside what the genome
carries; `results/capacity_by_length.tsv` counts the genomes read
correctly by the length of the motif. `ERRORS` (default `0.04 0.08`) and
`READS` (reads per segment, default 600) set the simulation.
