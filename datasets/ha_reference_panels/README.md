# Haemagglutinin reference panels

Nucleotide records of the influenza haemagglutinin (HA) segment from the
NCBI nuccore database, one FASTA per subtype: `panels/H1.fasta` …
`panels/H16.fasta` and `panels/B.fasta`, 4,484 records in all, downloaded
on 2026-11-28. They are sequences, not reads: the dataset is used to ask
how specific a pattern or an anchor is across a wide range of
haemagglutinins, far beyond the references flucut ships.

`accessions/<subtype>.txt` lists the accessions of each panel, so the
same records can be fetched again.

## samples.tsv (one row per panel)

| column | meaning |
|---|---|
| `sample` | the subtype of the panel (`H1` … `H16`, `B`) |
| `panel_path` | the FASTA of the panel |
| `accessions_path` | the accessions of the panel, one per line |
| `records` | the records in the FASTA |
| `records_requested` | the records asked from NCBI |
| `database`, `query` | the Entrez database and the full query |
| `download_date` | the day the FASTA was written |
| `min_length`, `median_length`, `max_length` | the lengths of its records |

## How the panels were made

`download_panels.sh` searches nuccore for each subtype and writes the
FASTA, the accession list and `samples.tsv`. The filters are:

* length 1600–2000 nt (the HA segment is about 1700 nt), which keeps
  complete and near-complete coding sequences;
* `hemagglutinin` in the record title;
* release date 2023-01-01 to 2026-12-31 for the common subtypes (H1, H3,
  H5, H7, H9 and B), everything available for the rare ones;
* at most 300 records per subtype, taken at even spacing from the
  numerically sorted list of matching record ids, so that a rerun selects
  the same records;
* records whose description does not carry the subtype are dropped,
  because Entrez matches the subtype anywhere in the record.

The subtype of influenza A is matched by listing its neuraminidase
combinations (`H5N1`, `H5N2`, …), because the subtype names are indexed
as whole tokens; influenza B is matched by its organism identifier. The
full query of each panel is in `samples.tsv`.

Almost all records are annotated as a complete HA coding sequence; a
small share (up to about 15 per cent in H6, H9 and H13) are partial
coding sequences long enough to cover the cleavage site. Many records
also carry part of the untranslated regions of the segment, which is why
the lengths run above the roughly 1700 nt open reading frame. Influenza B
HA is longer, about 1750–1880 nt.

The panels on disk are the download of 2026-11-28 and are reused as they
are; running the script again would fetch the records anew.

## Used by

`code/studies/fusion_peptide_anchor` (the uniqueness of the fusion-peptide
anchor over the panels).
