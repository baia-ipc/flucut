# How the runs were chosen

58 public influenza runs were selected from NCBI SRA and ENA on
2026-11-28, and 52 of them downloaded, so that the amplification
primers, the flow-cell chemistry and the sequencing platform differ
across the set. The purpose is to measure the internal Uni12 priming
site in the H5 haemagglutinin (`../site/priming_site.yaml`) on more
than one laboratory's protocol. The site is specific to H5 (the match
to the primer's 3' end is made by silent third-position bases only H5
carries; see `manuscript-preparatory-work/study-result-summaries/priming_site_across_protocols.md`),
so H5N1 was the admission rule.

## Files

| file | what it is |
|---|---|
| `runs.tsv` | the 58 runs selected, one row each: platform, instrument, project, the subtype IRMA called, primers, chemistry and basecaller with the source of each, spots, deposited segments, whether downloaded, role |
| `manifest.tsv` | the input of the download and of the processing: run, platform, project, arm, sample (the 52 downloaded) |
| `checksums.tsv` | size and MD5 of each downloaded file, local and as ENA serves it |
| `select_runs.py` | the queries and the admission rule, to rebuild the candidate table |
| `download_runs.sh` | the download, as it was run: `download_runs.sh manifest.tsv <reads dir>` |

`../samples.tsv` takes its `instrument`, `primers`, `chemistry`,
`basecaller` and `spots` from `runs.tsv`; the sources of each value are
here.

The reads are in `public_sequencing_runs/readsets/<run>/`, each with a
`download_date.txt`; the log of the download is
`code/datasets/public_protocol_runs/selection/download_runs.sh`. Files were
fetched from ENA over HTTPS with curl 8.5.0, and each was checked with
`gzip -t` before being accepted.

## What varies

| project | runs | platform | what it contributes |
|---|---|---|---|
| PRJNA1416438 | 30 | GridION | three primer sets on the same samples |
| PRJNA1374278 | 6 | MinION | R10.4.1 chemistry, and Opti primers on non-H5 subtypes |
| PRJNA1062777 | 4 | MinION | R9.4.1 chemistry, and no Uni12 at all |
| PRJNA1102327 | 7 | NextSeq 2000 | Illumina, the primer's codon in the deposited consensus |
| PRJNA1114404 | 3 | MiSeq | MBTuni primers on Illumina |
| PRJNA1207547 | 2 | NextSeq 2000 | a second Illumina source, other host and year |

**PRJNA1416438** ("Surveillance on California dairy farms reveals
multiple sources of H5N1") has its SRA design descriptions divided into
three primer arms - universal IAV primers, MBTuni IAV primers and Opti
IAV primers - and all 27 of its samples appear in all three arms, on
the same instrument with the same library kit. Ten of those samples are
taken here, three runs each, so the primer set is the only thing that
differs within a sample.

**PRJNA1374278** was taken for its R10.4.1 chemistry. IRMA calls its
six runs H6N2, H7N6, H7N6, H11N2, H4N2 and H3N1: none of them H5,
although they are amplified with Opti primers (see below).

**PRJNA1114404** also provides the Cornell nanopore runs used
elsewhere; the Illumina ones listed here are different samples with the
same MBTuni primers. The project has nine of them, but eight are milk
from one animal (B2408700) and the ninth is urine from another, so they
are mostly near-replicates. Three were downloaded, one of each material
and covering both animals:

| run | sample | spots |
|---|---|---|
| SRR29165097 | B2408700-NS, nasal swab | 1,193,755 |
| SRR29165102 | B2408700-MILK-PBS-10, milk | 862,155 |
| SRR29165096 | B2410989-URINE-54, urine, second animal | 711,905 |

The other six are in `runs.tsv` with `downloaded` set to `no`; each is
about 360 MB.

## How much the metadata states

The primer scheme is taken from the SRA design description of each
experiment, never guessed from the reads.

- **PRJNA1374278 states its primers in its publication, not in SRA.**
  The SRA record gives the flow cell (R10.4.1) and the library kit
  (SQK-RBK114.24) but not how the segments were amplified. Low et al.
  2025 (Sci Rep, `10.1038/s41598-025-32771-8`) give them in their
  Table 3: `GTTACGCGCC` followed by `AGCAAAAGCAGG`, `AGCGAAAGCAGG` or
  `AGTAGAAACAAGG`, cited to Mitchell et al. 2021 method B. The
  `GTTACGCGCC` tail is the Opti1 tail, so these are Opti primers. The
  same paper gives the basecaller, Dorado v7.0.2 with the high-accuracy
  model v4.3.0.
- **PRJNA1102327 does not state its primers.** Its design description
  is "WGS of Influenza A" and its library selection is RANDOM. These
  runs were chosen because their deposited consensus carries the
  primer's codon at the site, but the scheme is not on record. The same
  is true of SRR34913296 from this project.
- **PRJNA1207547 is in the same position**, recorded as WGS / RANDOM
  too.

The four runs of the trimmer benchmark, which preceded this selection:

| run | project | what SRA states | library |
|---|---|---|---|
| SRR36760543 | PRJNA1400594 | SuperScript IV one-step RT-PCR kit with universal IAV primers | WGS / RT-PCR |
| SRR36760506 | PRJNA1400594 | the same | WGS / RT-PCR |
| SRR36760520 | PRJNA1400594 | the same | WGS / RT-PCR |
| SRR34913296 | PRJNA1102327 | "WGS of Influenza A" - no primers named | WGS / RANDOM |

All 63 experiments of PRJNA1400594 carry that one design description.

Flow-cell chemistry and basecaller are recorded for no run in SRA.
There are no run-level attributes for them, ENA serves reads with the
original FASTQ headers replaced, and no submitted original files are
kept for these projects, so the basecaller fields that nanopore headers
normally carry are gone. Where chemistry is known from SRA it comes
from a kit name in the design text: SQK-LSK109 implies R9.4.1,
SQK-RBK114 and SQK-NBD114 imply R10.4.1. The publications fill two of
the three nanopore projects:

| project | runs | basecaller | from |
|---|---|---|---|
| PRJNA1374278 | 6 | Dorado v7.0.2, high-accuracy model v4.3.0 | Low et al. 2025 |
| PRJNA1062777 | 4 | Guppy 5.0.11, fast mode | Chaves et al. 2024 |
| PRJNA1416438 | 30 | not stated | Campbell et al. 2026 names the three primer sets and the GridION, but no basecaller |

Chaves et al. do not name the BioProject, so that row is matched on the
library kit (SQK-PCB109), the flow cell (R9.4.1 FLO-MIN106D) and the
laboratory rather than on a stated accession.

## Which samples have deposited segments

PRJNA1102327 deposits a full segment set per isolate. Most samples here
do not. Searching nuccore for each sample name (the links from
BioSample to nuccore are absent even for samples whose records exist,
so the name is the only way):

| project | deposited segments |
|---|---|
| PRJNA1102327 | yes, 8 per isolate |
| PRJNA1207547 | HA only, one record per run |
| PRJNA1114404 | none for the nine Illumina samples |
| PRJNA1416438 | none |
| PRJNA1374278, PRJNA1062777 | sample titles are generic, nothing to search |

The search was checked against two Michigan samples whose records are
known to exist (`24WP00295`, `25NE00167`): both return their eight
segments. `../fetch_deposited_ha.py` fetches the deposited
haemagglutinins by BioSample (see `../README.md`).

## Scripted, and not

`download_runs.sh` is the script that was run, unchanged.
`select_runs.py` is a **reconstruction**. The selection itself was
interactive: queries against SRA and ENA, reading design descriptions,
following projects that looked promising. The script holds the queries
and the admission rule, so the candidate table can be rebuilt and
extended, but it is not a transcript of the session and will return a
superset as SRA grows. Three things in `runs.tsv` were established by
hand and are not reproduced by it:

- which ten of the 27 paired samples of PRJNA1416438 were taken, and
  which three of the nine Cornell MiSeq runs;
- the `deposited_segments` column, which came from searching nuccore by
  sample name after the BioSample links proved empty;
- the citations in `primer_scheme_source`, read from the publications.

## Redoing the selection

The run list was built from the SRA design descriptions, which are the
only place the primer scheme appears. For one project:

    # esearch_ids.py no longer exists: it turned a list of accessions into
    # NCBI ids with esearch. Any equivalent will do, for example
    #   esearch -db sra -query "$(paste -sd' OR ' accessions.txt)" | efetch -format runinfo
    # The scan at deposited_consensus_scan/ queries NCBI and ENA from
    # scripts/ncbi.py and scripts/project_runs.py, which solve a different
    # problem (records to runs) but show the request patterns.

and the design description of each experiment is the
`DESIGN_DESCRIPTION` element of its experiment XML
(`efetch.fcgi?db=sra&rettype=xml`). Grouping a project's runs by that
string is what revealed the three arms of PRJNA1416438; joining it to
the BioSample of each experiment is what showed the arms are paired
within sample.
