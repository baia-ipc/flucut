# Subtype reads

flucut names the HA and the NA subtype of a sample from the votes of
probes taken from its first reads (more of them when a segment has too
few votes). Two remarks come from those reads:

- **a second subtype**: the reads with several voting probes which all
  vote for one subtype other than the leading one, beyond those expected
  by chance. When the excess is at least a number of reads and a share
  of the reads counted (`SUBTYPE_READS_MIN_EXCESS`, `_MIN_SHARE` in
  `src/analysis/subtype-reads.h`), flucut remarks a second HA or NA
  subtype, as a mixed infection, a contamination or barcode crosstalk
  gives;
- **a distant reference**: the reads whose probes vote for several
  subtypes at once (scattered reads). When they are most of the reads of
  the HA or the NA (`SUBTYPE_READS_SCATTERED_SHARE`), flucut remarks
  that the reads of that segment fit no reference of the set
  (`distant_ha_reference`, `distant_na_reference`).

This evaluation runs flucut on every sample of a dataset and collects
both, with the agreement of the probes within a read for every segment
and reference (from the messages). On simulated samples, whose second
subtype is known, it counts the false and the missed remarks and
compares other threshold rules; on samples with an IRMA consensus, it
puts the scattered reads beside the identity of the consensus to its
closest reference.

## Run

```bash
code/studies/subtype_reads/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/subtype_reads/inhouse_nanopore/<build>
```

| step | what it does |
|---|---|
| `flucut` | flucut on each sample (`JOBS` at a time, one thread each); the summary and the messages are kept in `work/flucut/<sample>/`, the trimmed reads are not. A sample already done is not run again |
| `collect` | `samples.tsv`, `subtype_reads.tsv`, `read_agreement.tsv` |
| `tables` | the tables below; those against the truth only for simulated samples |
| `distance` | the identity of each HA and NA consensus to the reference set, beside the scattered reads (only if the dataset gives `irma_dir` and the resource `reference_panel`) |

flucut is given the **first file** of a sequenced sample (`reads_1`, or
the first file of reads of that directory, in name order): it counts the
subtypes in the first reads of the first file, so the counts are those
of a run on the whole sample. It runs with `-D -j 1`, the sample's
`flucut_options`, and `-r <flucut_references>` if the dataset names that
resource; otherwise with its built-in references.

A **simulated sample** has no reads: its row says how to simulate them,
and they are simulated in `work/` for flucut and removed. Each strain is
simulated by `read-simulation simulate` (`--shuffle
--first-site`, the error rate and seed of the row, its own read names),
and a mix is joined by `read-simulation mix` in the order
of `mix_seed`. Simulating is the slow part of a run on simulated
samples.

`settings.yaml` gives the threshold rules compared (`min_excess`,
`min_share`) and the bands of the distance tables.

## What the dataset must give

`samples.tsv`, one row per sample: `sample`, and either

- `reads_1` (a sequenced sample), or
- the simulation: `genome` and `minor_genome` (names in the resource
  `genomes`; `minor_genome` empty for one strain), `minor_share`,
  `error_rate`, `seed`, `minor_seed`, `mix_seed`, `reads_per_segment`
  and, for a scarce NA, `na_reads` (the reads of the NA instead).

Optional columns: `series` (the samples of one series are tabled apart
and never pooled with another, e.g. simulations of different depth),
`run` (the table by run), `label`, `subtype` (the subtype the sample is
known to be, copied into the tables), `flucut_options`,
`irma_dir` (the IRMA run whose `A_HA_*.fasta` and `A_NA_*.fasta` are
the consensus).

Resources (`dataset.yaml`):

| resource | |
|---|---|
| `genomes` | simulated samples: the sheet of the genomes (in the code repository), a table with `genome`, `subtype` (e.g. H5N1) and `fasta` (a file name relative to `genome_fastas`) |
| `genome_fastas` | simulated samples: the directory of the data tree holding the files named in the `fasta` column |
| `flucut_references` | a reference set given to flucut with `-r` |
| `reference_panel` | the reference set the consensus is aligned to (records titled with their segment and subtype) |

## Results

| file | content |
|---|---|
| `samples.tsv` | one row per sample: its columns of the dataset, the file flucut read (`simulated` for a simulated one), the reads in it and the subtype flucut names |
| `subtype_reads.tsv` | one row per sample and gene: `expected_second` (simulated: the HA or NA subtype of the minor strain where it differs from the major one, `none` otherwise; empty for a sequenced sample), then what flucut reports: `leading`, `second`, `reads` (with several voting probes), `leading_reads`, `leading_share`, `second_reads`, `second_expected`, `second_excess`, `second_share`, `above_threshold`, `scattered_reads`, `scattered_share`, `distant_reference` (empty where the build does not write it, or where no read was counted) |
| `read_agreement.tsv` | one row per sample, segment and reference with votes: the reads with several voting probes, the reference and its subtype, its votes and those of the segment, the reads whose probes all vote for it and those expected if the probes voted independently of their read |
| `by_gene.tsv` | per series and gene: samples, reads counted (median, range), samples by reads of a second subtype (0, 1, 2, 3 or more), above the threshold, with a distant reference |
| `second_subtype_samples.tsv` | the samples with at least one read of a second subtype |
| `by_run.tsv` | per run: the leading subtypes of its samples, the second subtypes seen in them (reads) and the samples above the threshold |
| `one_subtype.tsv` | simulated: the samples with one subtype in the gene, how many are remarked, the most reads of a second subtype and the highest excess |
| `remarked.tsv`, `by_fraction.tsv` | simulated: the samples remarked with the right second subtype (the minor strain's, as the second or, in an even mix, the leading subtype), per pair and minor share, and per minor share |
| `threshold_scan.tsv` | simulated: for each rule (`min_excess`, `min_share`), the samples of one subtype remarked and those of two remarked rightly, per minor share; the remark computed from the excess, not taken from flucut |
| `agreement_single.tsv`, `agreement_detected.tsv`, `agreement_lowest.tsv` | simulated: the agreement statistic of each segment (the largest excess of reads agreeing on a reference other than the leading one) in the samples of one strain; the mixes above its highest value; the lowest minor share above it in every sample |
| `consensus_identity.tsv` | the identity of each HA and NA consensus to its closest record of `reference_panel` (minimap2 `-x map-ont -c`) |
| `reference_distance.tsv`, `reference_distance_by_identity.tsv`, `reference_distance_by_share.tsv` | the scattered share of each segment beside that identity; by band of identity (segments, median and highest share, those remarked distant) and by band of share (lowest and highest identity) |

## Scripts

| script | role |
|---|---|
| `scripts/simulated_samples.py` | the reads of a sample: its first file, or the simulation |
| `scripts/run_samples.py` | flucut on every sample, in parallel |
| `scripts/flucut_output.py` | reading the JSON summary and the messages of flucut |
| `scripts/collect.py` | the three tables of all samples |
| `scripts/tables_io.py` | reading and writing the tables |
| `scripts/sample_tables.py` | `by_gene`, `second_subtype_samples`, `by_run` |
| `scripts/truth_tables.py` | `one_subtype`, `remarked`, `by_fraction` |
| `scripts/threshold_scan.py` | `threshold_scan` |
| `scripts/agreement_tables.py` | the agreement tables |
| `scripts/consensus_identity.py`, `scripts/reference_distance.py` | the `distance` step |

Tests: `make test` in `code/studies`.
