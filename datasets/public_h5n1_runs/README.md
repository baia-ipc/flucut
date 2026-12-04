# Public H5N1 Nanopore runs, trimmed in seven ways

Three public Nanopore runs of H5N1 from wild birds of Massachusetts
(BioProject PRJNA1400594), whose GenBank records were made from the
untrimmed reads. They are the Nanopore runs of the trimmer benchmark
(`code/benchmark/public_runs/run-real-nanopore.sh`), run on 2026-11-27
with flucut d26b9b1. Their choice is described in
`manuscript-preparatory-work/study-result-summaries/public_data_and_database_scan.md` (section 2.3).

Nothing is copied here. The reads are in
`datasets/public_runs/readsets/<run>/`; each trimmer's output is in
`processed/<trimmer>/raw/public_runs/<run>/`, its mapping in
`processed/minimap2-isolate-references/<trimmer>/public_runs/<run>/` and its assembly in
`processed/IRMA/<trimmer>/public_runs/<run>/`.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample` | the SRA run |
| `platform`, `project` | `nanopore`; the BioProject |
| `isolate`, `isolate_records` | the isolate and the accessions of its eight GenBank records |
| `reads_1` | the reads, as downloaded from ENA (2026-11-27) |
| `isolate_path` | the eight records of the isolate (coding sequences), FASTA |
| `trimmings_dir` | the outputs of the benchmark for this run (below) |

`trimmings_dir` holds, for the untrimmed reads (`untrimmed`) and for each
arm of `trimmings.tsv`: `<arm>.fastq.gz` (the reads), `<arm>.bam` (the
reads mapped to the isolate's records, minimap2 `-ax map-ont`) and
`irma_<arm>/` (IRMA 1.4.0, FLU-minion); for the flucut arms also
`<arm>/flucut_summary.json`.

## Resources

| name | file | content |
|---|---|---|
| `trimmings` | `trimmings.tsv` | the seven arms: `arm`, `program`, `references` (for flucut: the resource of the references it was given, or `isolate` for the isolate's records; empty: none or not flucut), `options` |
| `left_primer` | `uni12.fasta` | the two forms of Uni12, the primer at the 5' (left) end of the amplicons |
| `builtin_references` | in `public_sequencing_runs/readsets/flucut_builtin_references/` | flucut's built-in reference set (168 records) the `flucut` arm used |
| `complete_genome` | in `public_sequencing_runs/readsets/h5n1_complete_segments/` | the complete genome of another H5N1 (QB222556-QB222563), the references of `flucut-references` |
