# Public H5 Nanopore runs, trimmed in seven ways

Three public Nanopore runs of H5 viruses (two H5N1, one H5N5) from wild
birds of Massachusetts (BioProject PRJNA1400594), whose GenBank records were made from the
untrimmed reads. They are the Nanopore runs of the trimmer benchmark
(`code/benchmark/public_runs/run-real-nanopore.sh`). Their choice is
described in
`manuscript-preparatory-work/study-result-summaries/public_data_and_database_scan.md`
(section 2.3).

Nothing is copied here. Paths are written from the data root (the
directory holding `datasets/`, `processed/` and `references/`):

| what | where |
|---|---|
| the reads and the isolate's records | `datasets/public_runs/readsets/<run>/` |
| the reads of each arm | `processed/<program>/raw/public_runs/<run>/` |
| their mappings to the isolate's records (minimap2 `-ax map-ont`) | `processed/minimap2-isolate-references/<program>/public_runs/<run>/` |
| their IRMA runs (1.4.0, FLU-minion) | `processed/IRMA/<program>/public_runs/<run>/` |

The `raw` folders hold the untrimmed reads.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample` | the SRA run |
| `platform`, `project` | `nanopore`; the BioProject |
| `isolate`, `isolate_records` | the isolate and the accessions of its eight GenBank records |
| `reads_1` | the reads, as downloaded from ENA |
| `isolate_path` | the eight records of the isolate (coding sequences), FASTA |

## The arms (trimmings.tsv)

One row per way of trimming. `references` is, for flucut, the resource
holding the references it was given (`isolate`: the isolate's own
records); empty for flucut with `-r off` and for the other programs.

| arm | program | references | stored folder |
|---|---|---|---|
| `flucut` | flucut | `builtin_references` | `flucut-default` |
| `flucut-r-off` | flucut `-r off` | none | `flucut-no-references` |
| `flucut-isolate` | flucut | `isolate` | `flucut-isolate-references` |
| `flucut-references` | flucut | `complete_genome` | `flucut-references` (IRMA only) |
| `cutadapt` | cutadapt 4.9 | none | `cutadapt` |
| `bbduk` | BBDuk | none | `bbduk` |
| `irma-core` | the trimmer of IRMA-core | none | `irma-core` |

The primers of cutadapt, BBDuk and IRMA-core are the Uni12 forms
(`left_primer`) and the MBTuni13 primer at the right end; the exact
options are in the `options` column.

## Resources

| name | file | content |
|---|---|---|
| `trimmings` | `code/datasets/public_h5nx_runs/trimmings.tsv` | the arms above |
| `left_primer` | `references/public_h5nx_runs/uni12.fasta` | the two forms of Uni12, the primer at the 5' (left) end of the amplicons |
| `builtin_references` | `references/flucut_builtin_references/flu-ab-references-v3-v1.fasta` | flucut's built-in reference set (168 records), used by the `flucut` arm |
| `complete_genome` | `references/h5n1_complete_segments/QB222556-QB222563.fasta` | the complete genome of another H5N1 (QB222556-QB222563), the references of `flucut-references` |
