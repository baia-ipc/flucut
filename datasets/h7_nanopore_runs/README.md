# Public H7 Nanopore runs

Four public Nanopore runs of H7 influenza A, downloaded from the ENA on
2026-11-28, with the haemagglutinin record deposited for the same virus.
One run is a low pathogenic H7N3, three are highly pathogenic (H7N7,
H7N3, H7N6), so the set holds both readings of the cleavage site: a
monobasic one and a multibasic one.

The H7 are the test of a reading longer than the window a program prints:
in the highly pathogenic H7N3 the basic run reaches further back than the
eight residues flucut reports.

| run | subtype | pathotype | deposited HA |
|---|---|---|---|
| SRR26260576 | H7N3 | LPAI | ON614812 (also ON614820) |
| SRR31013464 | H7N7 | HPAI | PQ064118 |
| SRR31013468 | H7N3 | HPAI | MH342039 |
| SRR31649752 | H7N6 | HPAI | PQ675396 |

The pathotype of each run was established by reading the HA1/HA2 junction
of the deposited translation of the same strain, not from any published
text; `pathotype_source` says for each run which record was read and how
the record was matched to the run.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample` | the SRA run |
| `platform`, `instrument` | `nanopore`, and the sequencer |
| `project`, `biosample` | the BioProject and the BioSample |
| `subtype` | the subtype of the deposit |
| `pathotype` | `HPAI` or `LPAI`, established as above |
| `pathotype_source` | the record it was established from, and how the record was matched to the run |
| `deposited_ha_path`, `ha_accession` | the deposited haemagglutinin |
| `host`, `country`, `collection_year` | what the BioSample states |
| `bases` | the bases of the run |
| `reads_1` | the reads |
| `reads_2` | empty (single-end reads) |
| `flucut_dir` | what flucut wrote |
| `irma_untrimmed_dir`, `irma_dir` | IRMA on the untrimmed reads and on the reads flucut wrote |
| `note` | what the deposit says about the library |

## How the set was made

`download_runs.sh` fetches the reads of the four runs and the deposited
haemagglutinins by accession. The runs were found on 2026-11-28 by
searching the ENA portal for Nanopore runs of influenza A and filtering
for H7, and NCBI SRA for each neuraminidase combination (`H7N1` …
`H7N9`) with the Nanopore platform; the haemagglutinin records were found
in nuccore by strain name. The queries are in the script.

The reads on disk are that download and are reused as they are.
`reads/<run>/download_date.txt` records the day.

## Used by

`code/studies/cleavage_site_verdicts` (what flucut reads at the cleavage
site, against the deposited haemagglutinin).
