# In-house Nanopore samples

104 samples of the laboratory's influenza sequencing, 2022-2026, chosen
from the sample sheet as the barcodes whose isolates read K at HA residue
351 (`artefact`, 90) and controls reading I (`control`, 14: one from each
of ten runs spread over the dates among the runs with artefact samples,
and four more). The selection, from the 291 isolates of the sheet, is
`sample_sheet/manifest.tsv` (column `selected`; see "The sample sheet"
below).

The raw reads stay under `/storage/virology/flu_sequencing/`, reached
through `datasets/inhouse_nanopore/readsets/<run>/<barcode>/`. Each
sample's outputs sit under `processed/`, one directory per program and
input:

| what | where |
|---|---|
| flucut on the raw reads | `processed/flucut-default/raw/inhouse_nanopore/<run>/<barcode>/` |
| IRMA on the trimmed reads | `processed/IRMA/flucut-default/inhouse_nanopore/<run>/<barcode>/` |
| IRMA on the raw reads | `processed/IRMA/raw/inhouse_nanopore/<run>/<barcode>/` |

The columns `flucut_dir`, `irma_dir` and `irma_untrimmed_dir` of
`samples.tsv` give them per sample, and the other `*_dir` columns give
the arms that differ in how deletion reads are handled.

To process the samples again, into a new directory, run
`eval-tools/sample-runner` of the flucut repository on this dataset
file: it takes the flucut build and IRMA from `tools:` and its settings
from `pipeline:` (below).

    sample-runner run -v --jobs 6 dataset.yaml /path/to/out
    sample-runner collect dataset.yaml /path/to/out

## samples.tsv (one row per sample)

| column | meaning |
|---|---|
| `sample` | `<run>/<barcode>` |
| `label` | the short name of the sample in tables and figures: date, run number, barcode |
| `run`, `barcode` | the sequencing run folder and the barcode |
| `role` | `artefact` (the sheet reads K at HA 351) or `control` (I) |
| `host` | `human` where the sheet says so, otherwise empty (avian) |
| `selection` | why the sample is in the set |
| `reads_source`, `reads_1` | where the raw reads are (a FASTQ file or a directory of them) |
| `platform` | `nanopore` for every sample |
| `flucut_dir` | flucut's output: trimmed reads, `flucut_summary.json` |
| `posthoc_dir` | flucut-posthoc's output: `posthoc_summary.json`, `reads.tsv.gz` |
| `irma_dir` | IRMA on the reads written by flucut |
| `irma_untrimmed_dir` | IRMA on the raw reads (for six samples, a run of the laboratory's made before this processing, copied into the per-sample directory) |
| `alignments_dir` | the references chosen for the sample (`references.fasta`, `references.json`) and minimap2's alignments of the raw reads to them (`alignments.bam`, `alignments.json`), made by sample-runner's steps `references` and `alignments`; amplicon-classifier reads them instead of mapping again |
| `log_dir` | the logs of each processing step, with GNU time (`results/processing/sample-runner/raw/inhouse_nanopore/logs/<run>/<barcode>/`) |
| `subset` | `ten samples of the timed run` for the ten samples first processed to measure the processing time (summarised apart) |
| `subtype` | the subtype in the isolate names of the sample sheet (`isolates.tsv`), joined with `+` where a barcode's isolates differ |
| `full_templates_differences_path` | the positions where IRMA on all of flucut's reads (`irma_dir`) and on its full templates only (`irma_full_templates_dir`) differ, classified by `consensus_by_deletion_handling` (`.../results/<run>/<barcode>/comparison/differences.tsv`); sample-runner takes them as its `deletion_reads` pair |
| `irma_full_templates_dir` | IRMA on the full templates only: the reads of the same flucut build written by read class (`--by-category`), class full (arm B of `consensus_by_deletion_handling`, in `results/studies/consensus_by_deletion_handling/inhouse_nanopore/results/<run>/<barcode>/irma/`) |
| `flucut_classes_dir` | the reads of the same flucut build written by read class (`--by-category`: `<name>.full.fastq.gz`, `.internal.`, `.deletion.`, `.other.`), in `.../results/<run>/<barcode>/flucut/` of the same results |
| `flucut_deletions_cut_dir` | the reads of flucut commit 21ed02a with a patch that cuts each deletion read at its junction into its two flanks (`<name>.fastq.gz`; arm C of `consensus_by_deletion_handling`), in `.../results/<run>/<barcode>/arm_c/flucut/` |
| `irma_deletions_cut_dir` | IRMA on those reads (arm C), in `.../arm_c/irma/` |
| `irma_no_deletion_reads_dir` | IRMA on the reads of `flucut_dir` without those of the class deletion (arm D), in `.../arm_d/irma/` |
| `irma_log_path` | the log of the IRMA run of `irma_dir`, with the measures of GNU time |
| `mixed_with` | another virus the barcode also holds, if any: Run 35 barcode 43 holds the H9N2 virus of its run beside its H5N1 (`manuscript-preparatory-work/study-result-summaries/unresolved_subtype_calls.md`, 3.1) |
| `chemistry` | the flow-cell chemistry as the basecalling model in the read headers gives it: `R10` (R10.4.1), `R9` (R9.4.1) or `not recorded` (the Porechop-demultiplexed files of five 2022 samples, which name no model); taken from `results/studies/read_classification_vs_mapping/inhouse_nanopore/results/samples.tsv` |

## isolates.tsv (one row per isolate)

Two barcodes carry two isolates each, so 106 rows for 104 samples.
`expected_residue` is the residue expected at HA 351 (I for every
isolate), `sheet_residue` the one the sample sheet gives.

## Resources

| name | content |
|---|---|
| `reference_panel` | flucut's built-in influenza A reference set (`references/inhouse_nanopore/segment_references/`) |
| `posthoc_reference_panel` | the reference set flucut-posthoc mapped the reads to (`references/inhouse_nanopore/segment_references/`), in whose coordinates its deletion junctions are given |
| `consensus_changes` | the consensus positions that differ between raw reads and flucut (`trimming`) and between all reads and full templates only (`deletion_reads`), one row per position, with the markers whose window holds it; residues numbered on `flu-a-references-v1.fasta` (H5 HA on QB222559.1, from its Met, so that the primed residue is 351) (`results/processing/sample-runner/raw/inhouse_nanopore/tables/`) |
| `consensus_markers` | flucut's marker calls on the consensus of each arm of the same pairs (same directory) |
| `internal_sites`, `recurrent_sites` | the internal priming sites the mapping finds in each sample, and merged over the samples (`results/studies/read_classification_vs_mapping/inhouse_nanopore/results/`) |
| `site_reference`, `priming_site` | the H5 reference holding the Uni12 priming site (HA residue 351) and the site's coordinates, primer and codons (`references/inhouse_nanopore/priming_site/priming_site.yaml`) (`priming_site_codon`) |
| `deletion_junctions` | the deletion junctions of each sample and the junctions of each read (`results/studies/deletion_junction_features/inhouse_nanopore/results/by_sample/`) |
| `deletion_junction_table` | the same junctions in one table, at least 2 reads each (`results/studies/deletion_junction_features/inhouse_nanopore/results/junctions.tsv.gz`) |
| `consensus_differences` | one row per position where the consensus of all reads (arm A) and that of the full templates only (arm B) differ, with the allele counts of both and the test of the minority-allele shift (`results/studies/consensus_by_deletion_handling/inhouse_nanopore/report/tables/differences.tsv`) |
| `sample_sheet_manifest`, `sample_sheet_skipped` | the manifest and the skipped rows of the sample sheet (`sample_sheet/`) |
| `flucut_subtypes` | the subtype flucut names for each sample, from a run of its own on the reads (`results/studies/residue_calls_by_trimming/inhouse_nanopore/results/summary/`) |
| `consensus_readings` | how the IRMA consensus of each sample reads at the haemagglutinin cleavage site, with the reading frames of HA1 and HA2, the motif taken from the reads and how far the consensus departs from them there (`results/studies/consensus_site_vs_reads/inhouse_nanopore/results/samples.tsv`) |

`processed_with`, where given, names the flucut commit of the outputs in
the per-sample directories. Without `tools: flucut`, sample-runner runs
the flucut built from this repository and writes the build it ran to
`flucut/flucut_build.json` of each sample.

## Tools

| name | what |
|---|---|
| `nextclade_dataset` | Nextclade's H5 HA dataset (`tools/nextclade_datasets/`) |
| `vadr_models` | VADR's influenza models 1.6.3-2 (`tools/vadr_models/`) |
| `avian_flu` | the Nextstrain avian-flu repository, commit 5822ec0 (`tools/avian-flu/`) |
| `irma` | IRMA 1.4.0 |

## pipeline (settings of sample-runner)

IRMA's module FLU-minion working in `/dev/shm`; each sample's
references chosen from flucut's current reference set, as the public
records are; flucut's markers (`metadata/markers.yaml` at `HEAD`); and
the site read in every IRMA run: the codon of HA
residue 351 of the H5 reference QB222559.1
(`references/h5_reference.fasta`), motif 346-352 (GLFGAIA), where the
Uni12 primer anneals at CDS 1047-1058 and writes AAA (K) for ATA (I).
The keys are described in `eval-tools/sample-runner/docs/dataset.md`.

## The sample sheet (`sample_sheet/`, `scripts/`)

| file | content |
|---|---|
| `sample_sheet/GAKA_runinfo_SKH_2026-11-17.xlsx` | the laboratory's sample sheet (Sheet1): isolates, runs, barcodes, the residue read at HA 351 |
| `sample_sheet/manifest.tsv` | one row per isolate, run and barcode of the sheet, with the location of its reads, its role and whether it is selected (a barcode can appear twice if two isolates share it) |
| `sample_sheet/skipped.tsv` | the rows of the sheet not analysed, with the reason |
| `sample_sheet/old_analysis.tsv` | the ten samples of 2026_GAIA_GAKA, analysed before, with their IRMA runs |

`scripts/build_manifest.py` writes the manifest from the sheet and the
run folders under `/storage/virology/flu_sequencing/`: it splits cells
with several barcodes or runs (`sheet_cells.py`), matches the run names
of the sheet to the run folders (`read_locations.py`), lets the lab's
analysis folders decide between candidate runs (`isolate_evidence.py`),
and selects the samples (`sample_selection.py`). Run it from this
directory with a Python that has openpyxl, which it needs to read the
xlsx:

    python3 scripts/build_manifest.py -v sample_sheet/GAKA_runinfo_SKH_2026-11-17.xlsx \
        sample_sheet/manifest.tsv sample_sheet/skipped.tsv

`samples.tsv` holds the 104 selected samples (`reads_source`, `reads_1`
are `reads_source`, `reads_path` of the manifest).

## references/

`h5_reference.fasta`: the H5 HA reference QB222559.1 on whose coding
sequence the site of HA residue 351 is located (`pipeline: site:`).

`flu-a-references-v3.fasta` (resource `reference_panel`): flucut's
built-in influenza A reference set of November 2026, 136 records, four
per HA and NA subtype (md5 `7ec2891b7e1b6c9e1ed1dc2e3a293780`), as
flucut wrote it to its cache. The consensus of each sample is compared
with it (`code/studies/subtype_reads`).

`flu-a-references-v1.fasta` (resource `posthoc_reference_panel`):
the 40-record influenza A set flucut-posthoc of commit `21ed02a`
mapped the reads of these samples to (md5
`c2a3481e20a8fab2b9ae6b1ca3626581`), copied from flucut's cache. The
deletion junctions in `posthoc_summary.json` are given in its
coordinates (`code/studies/consensus_site_vs_reads`).
