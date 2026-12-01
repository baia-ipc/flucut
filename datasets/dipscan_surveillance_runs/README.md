# Surveillance runs of the DIPScan study

Public Illumina runs of the real samples on which DIPScan was evaluated
(Da Silva et al., PLoS Comput Biol 2026): routine influenza surveillance
of the French national reference centre (Paris, 24 Feb - 4 Apr 2025),
BioProject PRJNA1426172, paired NextSeq 500 reads of up to 151 bases of
fragmented RT-PCR amplicons. Each sample has a curators' label of the
segments with a deletion, and DIPScan's published breakpoints.

`samples.tsv` lists the four B/Victoria runs (`virus: B`); 13 runs are
downloaded (`reads/`), the nine others of influenza A.

| run | sample | read pairs | chosen as |
|---|---|---|---|
| SRR37298962 | FLU_202503174_B_S28 | 2,843,069 | deletion of low share (DIPScan only, PB1) |
| SRR37299073 | FLU_202502374_B_S76 | 2,623,461 | deletion flagged by the curators only (PB2) |
| SRR37299179 | FLU_202502660_B_S20 | 1,779,138 | deletion of high share (curators and DIPScan, PB2 and PB1) |
| SRR37299327 | FLU_202503821_B_S90 | 1,562,268 | no deletion |

The evaluations that use it: `trimmed_consensus`,
`primer_starts_by_mapping`, `deletion_share_vs_labels` (and, through
`datasets/illumina_amplicon_runs`, `primer_error_allowance`).

## Files

| path | what it is |
|---|---|
| `dataset.yaml`, `samples.tsv` | the dataset file and its samples (written by `make_samples.py` from `sra_subset.tsv`) |
| `reads/<run>/<run>_{1,2}.fastq.gz` | the reads of the 13 runs, from ENA (first public 22 Feb 2026), 2,759,144,127 bytes, MD5 as ENA states |
| `sra_runs.tsv` | all 531 runs of the BioProject (ENA portal), with sample name, sizes, MD5 sums and URLs |
| `sra_subset.tsv` | the 13 runs chosen (columns `chosen_as`, `reason`): small runs (at least 1.5 million read pairs) of each subtype, by what the curators and DIPScan say about deletions |
| `real_samples.tsv` | one row per curated sample (591: 555 samples, 36 controls): run, subtype, the curators' flags, DIPScan's result |
| `real_sample_segments.tsv` | one row per sample and segment: the curators' flag (`manual_defective`) and DIPScan's breakpoints, DelVG and full-length shares (the resource `labels`) |
| `read_termini.tsv` | what the first 400,000 reads of each file start with: conserved termini, their offsets and the tails in front of them |
| `scripts/` | `tabulate_real_samples.py` (the two label tables), `describe_read_termini.py` (`read_termini.tsv`) |

## How it was made

The labels come from DIPScan's analysis repository (Zenodo 20511607), kept
with the simulated dataset:

```bash
A=../dipscan_simulated_mixtures/publication/dipscan_analysis/pasteur-cnrvir-dipscan_analysis-97bdf63
code/studies/lib/fetch/ena_run_table.sh PRJNA1426172 > sra_runs.tsv
python scripts/tabulate_real_samples.py -s real_sample_segments.tsv \
    $A sra_runs.tsv > real_samples.tsv
code/studies/lib/fetch/fetch_ena_runs.sh sra_subset.tsv reads 4
python scripts/describe_read_termini.py reads/*/*.fastq.gz > read_termini.tsv
python make_samples.py > samples.tsv
```

The scripts need Python with openpyxl, pandas, docopt and loguru. The
curators wrote free text ("PB1, PA defectives"); `tabulate_real_samples.py`
reads it with the rules of the repository's `real_data/analysis.R`, and
gives the counts of Table 1A of the paper exactly (341 segments flagged by
both, 33 by the curators only, 286 by DIPScan only).

## What the reads are

The paper does not describe the laboratory protocol; SRA gives `PAIRED`,
`AMPLICON`, `VIRAL RNA`, `NextSeq 500`. From `read_termini.tsv`:

- the reads are fragments of amplicons: in influenza B 0.04-0.18% of the
  reads of either mate start at a segment terminus, the others inside a
  segment; no Illumina adapter (trimmed before submission);
- influenza B reads carry the IBV-GA2 tails: `G`, rarely `GGGGG`, in front
  of `AGCAGAAGC`, and up to `CCGGGTTATT` in front of `AGTAGAAACA` /
  `AGTAGTAACA`;
- influenza A reads carry up to `GCCGGAGCTCTGCAGATATC` in front of the
  Uni12 terminus and up to `CAGGAAACAGCTATGAC` (M13 reverse) in front of
  Uni13: not the MBTuni tails.

Not published: the second curation phase, DIPScan's corrected consensus
and variant tables, and 20 of the samples of the paper (not in SRA).
Licences: CC BY 4.0 for the article and the Zenodo records; SRA states
none.
