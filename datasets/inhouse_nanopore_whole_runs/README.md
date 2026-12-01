# Two whole in-house Nanopore runs

Every barcode of two Nanopore runs of the laboratory, 48 in all: Run 30
of 2024-09-03 and Run 24 of 2025-07-03 (24 barcodes each, R10). Five of
them are samples of `inhouse_nanopore`; the others are the rest of the
run, whatever they hold. They were chosen to see which HA and NA
subtypes the samples of one run share (`code/studies/subtype_reads`).

The reads stay under `/storage/virology/flu_sequencing/raw_data/` (the
`fastq_pass/barcodeNN/` directories of MinKNOW).

`samples.tsv` (written by `make_samples.py`, which lists the barcode
directories of the two runs): `sample` (`<run>/<barcode>`), `label`,
`run`, `barcode`, `role` (`inhouse_nanopore` for a sample of that
dataset, `other` for the rest), `reads_1`.
