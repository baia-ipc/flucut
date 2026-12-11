# Hosts of the public runs

The BioSample record of each of the 82 public runs of the study (75
influenza A, 7 influenza B; the runs of `public_runs_irma`), with the
host class used in the paper.

| column | meaning |
|---|---|
| `run`, `dataset` | the SRA run, and its dataset in Table 2 |
| `bioproject`, `biosample` | the accessions of the record |
| `sample_name`, `isolate_or_strain` | as in the record (`-` where it has none) |
| `host_recorded`, `isolation_source` | the `host` and `isolation_source` attributes, as written in the record |
| `collection_date`, `location` | the `collection date` and `geographic location` attributes |
| `host_class` | the class used in the paper (below) |
| `note` | what the record or its BioProject says that the class does not |

## Host classes

`human`, `chickens`, `quail`, `cattle`, `swine`, `ducks`, `wild birds` and
`environmental`. The class follows the host named in the record. Wild
birds are those the sample name, the BioProject or the authors of the paper
state as wild (the three H5Nx birds, the Canada geese of PRJNA1207547 and
the six runs of PRJNA1374278). Two runs of PRJNA1374278 name the host
Chicken in the record and are classed as wild birds, as noted in `note`.
Environmental runs (air and wastewater of dairy farms, PRJNA1416438) have
no host attribute.

## Source

NCBI, read on 2026-12-11: the SRA run table
(`efetch.fcgi?db=sra&id=<runs>&rettype=runinfo&retmode=text`) for the
BioSample of each run, the BioSample records
(`efetch.fcgi?db=biosample&id=<accessions>&retmode=xml`) and the BioProject
pages (`https://www.ncbi.nlm.nih.gov/bioproject/<accession>`). The ENA
record of ERR15108819 is the SAMEA accession given by the same calls.
