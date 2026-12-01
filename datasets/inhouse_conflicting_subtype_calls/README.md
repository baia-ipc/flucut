# Three in-house samples with conflicting subtype calls

Three samples of `inhouse_nanopore` whose HA or NA subtype was called
differently by two methods or two reference sets (column `conflict`):

- 2022-05-03 Run 35 barcode 43 (recorded H5N1): IRMA assembles the NA on
  an N1 reference from all reads and on an N2 reference from the full
  templates alone;
- 2022-06-29 Run 39 barcodes 27 and 32 (recorded H5N8): flucut with the
  40-record reference set of the processing named them H5N2.

The rows (`sample`, `label`, `run`, `barcode`, `subtype`,
`reads_1`) are those of `../inhouse_nanopore/samples.tsv`; the reads
stay under `/storage/virology/flu_sequencing/`.
`references/flu-a-references-v3.fasta` (resource `reference_panel`) is
flucut's built-in influenza A set of November 2026: 136 records, four
per HA and NA subtype (md5 `7ec2891b7e1b6c9e1ed1dc2e3a293780`).
