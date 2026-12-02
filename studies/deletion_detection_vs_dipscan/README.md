# Deletion detection against DIPScan

[DIPScan](https://github.com/pasteur-cnrvir/dipscan) finds internal
deletions (defective interfering genomes, DelVGs) in paired Illumina reads
of influenza by split alignment, and estimates the share of genomes with
the deletion. flucut makes no call: it puts the reads whose two ends lie
far apart on a segment into its class `deletion`. This evaluation runs
both tools on the same reads of samples with a simulated deletion and
compares them with each other and with the simulation:

- **detection**: does DIPScan select the simulated deletion, and how many
  of flucut's deletion reads carry its junction;
- **position**: DIPScan's breakpoints and the gap in the depth of flucut's
  deletion reads, against the simulated deleted bases;
- **share**: DIPScan's DelVG proportion and flucut's share of the depth
  from deletion reads, against the simulated share of reads;
- **the same reads**: the reads DIPScan aligns across the junction, by the
  class flucut gives them;
- **primers**: the reads in which flucut reports a primer, and those it
  calls internally primed;
- **read number**: the same genomes simulated with different numbers of
  reads, side by side.

## Run

```bash
code/studies/deletion_detection_vs_dipscan/run.sh \
    code/datasets/dipscan_simulated_mixtures/dataset.yaml \
    results/studies/deletion_detection_vs_dipscan/<output>
```

| step | what it does |
|---|---|
| `dipscan` | DIPScan (Nextflow and apptainer) on each subset whose samples have no `dipscan_dir`, all samples of the subset in one run, into `work/dipscan/<subset>/`; the samples are named by their `label` |
| `flucut` | flucut with the sample's `flucut_options` and `--by-category --deletions keep`, the two read files as two inputs, with the reference genome DIPScan uses, its records labelled with type and segment (`scripts/label_references.py`); `JOBS` samples at a time with `THREADS` threads |
| `compare` | per sample: the reads described (`describe_reads.py`) and the two tools compared (`compare_sample.py`, which reads DIPScan's final BAM and flucut's read files by class) |
| `summary` | per subset, the tables over its samples; the subsets with several samples of a genome (the simulations) side by side |
| `report` | the depth figures of each genome and the HTML report |
| `manuscript` | the detection by simulated share in the two simulated subsets with the fewest and the most reads, as a LaTeX table |

DIPScan is not changed: `dipscan_config` (given to Nextflow with `-c`)
adapts its apptainer profile to the machine. A run of DIPScan takes hours
(150 samples of 500,000 read pairs: about two hours on 6 processors), so
a dataset may give its stored output (`dipscan_dir`) instead.

## What the dataset must give

`samples.tsv`, one row per sample:

| column | |
|---|---|
| `sample` | required |
| `subset` | required: the samples of a subset are one DIPScan run |
| `label` | required: the sample's name in its DIPScan run (unique within the subset) |
| `genome` | required: the genome the sample was simulated from (a row of the deletions table) |
| `subtype` | required: `H1N1`, `H3N2`, `B/...`; the type of influenza is read from it |
| `delvg_read_share` | required: the share of the reads simulated from the genome with the deletion |
| `reads_1`, `reads_2` | required: the paired reads |
| `reference_path` | required: the reference genome DIPScan maps to (records named `<name>_seg<k>_<gene>`, influenza B names starting with `B_`) |
| `consensus_path` | the consensus for DIPScan's correction (run when all samples of a subset give the same one) |
| `dipscan_dir` | DIPScan's output for the subset of the sample, if it is not to be run |
| `flucut_options` | options of flucut, e.g. `-p illumina` |

The resource `deletions`: one row per genome, comment lines starting with
`#`, columns `genome`, `subtype`, `segment` (the reference record),
`positions` (first and last deleted base, 1-based), `deletion_length`,
`substitutions` and `coordinates`: `reference` when the positions are on
the reference genome (these deletions are compared and summarised),
`consensus` when they are known only on the consensus of the sample
(shown, not summarised).

The programs (for the step `dipscan`): `dipscan` (the clone of its
repository), `dipscan_config`, `nextflow` and `java_home` (Java 17 or
later). Optionally `caption_data` and `caption_truth`: the words the
LaTeX table uses for what the subsets are and where the deletions come
from.

## Results

| file | content |
|---|---|
| `tools.tsv` | flucut (version, checksum) and DIPScan (commit) |
| `samples/<sample>/segments.tsv` | per segment: the simulated deletion, DIPScan's selected and other breakpoints, junction reads, DelVG share, and flucut's deletion share of the depth, the gap in its depth and its deletion reads at the junction |
| `samples/<sample>/junction_reads.tsv` | the reads by their alignment in DIPScan's BAM (`deletion junction`, `other junction`, `no junction`, `not aligned`) and flucut class |
| `samples/<sample>/flucut_read_classes.tsv` | per read file: reads with primers at both, one or no end, and reads by class |
| `samples/<sample>/reads_description.tsv` | per read file: reads, lengths, reads with an exact conserved terminus |
| `subsets/<subset>/all_samples.tsv` | one row per sample: what each tool reports about the simulated deletion |
| `subsets/<subset>/by_share.tsv`, `by_share_A.tsv`, `by_share_B.tsv` | per simulated share (deletions on the reference; all, influenza A, influenza B): detections, medians of junction reads, position errors, primer shares |
| `subsets/<subset>/by_deletion.tsv` | per genome, over the samples with its deletion |
| `depths/by_share.tsv`, `depths/samples.tsv` | the simulated subsets side by side |
| `report/deletion_detection_report.html` | the report (figures embedded; the depth figures of other subsets linked from `report/figures/depth/`) |
| `report/figures/` | the figures as PDF and PNG: `deletion_detected`, `junction_position`, `deletion_share`, `junction_reads_by_class`, `primers_on_primer_free_reads`, `depth_effect`, `depth/<subset>_<genome>` |
| `manuscript/detection_by_share.tex` | the LaTeX table |

A junction is taken as the simulated one when both its ends are within 20
bases of it (`scripts/truth.py`). The gap in flucut's depth is compared
only with 10 or more deletion reads at the junction
(`scripts/sample_summary.py`).
