# Deposited consensus scan

Screens the consensus records deposited in a public sequence database for the
residue at an anchored motif, and follows the records that carry the variant
to their raw reads. It was written for the residue at the sixth position of
the HA fusion-peptide motif `GLFGA(.)AG` (isoleucine in wild type, lysine
where an internally primed amplicon has been assembled), but the query, the
motif and the residue are parameters.

This directory is a study of its own. It is not part of flucut and not
part of the flucut paper.

The counts are a property of the database on the date of the query. Every
table says which query was run and when; running again later gives other
numbers, which is correct.

## What it does

Four steps, each re-runnable on its own:

1. **fetch**: the records of an NCBI nucleotide query, with the query, the
   date and the count.
2. **screen**: six-frame translation, the motif as a regular expression, the
   residue at the chosen capture group reported per record. A positive control
   (a record known to carry the variant) is part of the run: if it does not
   come back positive, the run stops.
3. **link** and **runs**: for the records that carry the variant, the
   BioProject, BioSample and sequencing technology their GenBank entry names,
   the Entrez links to SRA (`elink` nuccore to sra), and, from ENA, the runs
   deposited under those projects and samples with their platform and library.
   Where an isolate name appears in a run's sample or library name the record
   is joined to that run. The report states how many of the records each path
   reaches, so a path that reaches only part of the set cannot pass for the
   whole set. Following BioSample alone reaches a minority of the records.
4. **measure**: runs listed in a table are mapped to their record with the
   codon masked (`NNN`), and the report gives the reads primed at the site and
   the residue they carry, the reads spanning the site and the residue they
   carry, and the enrichment of read starts at the site.

The enrichment is the figure that makes step 4 conclusive. On a fragmented
library a read start at any one position is common, so a share of reads
primed at the site proves nothing by itself. Forty-fold more starts at one
site than at the median position of the segment is internal priming, and
cannot be fragmentation.

A project that deposits runs is only a lead until its reads are measured:
where a project names its runs by library number rather than by isolate, the
record cannot be tied to a run by name, and no record in the set has an Entrez
link to SRA.

## Run it

    conda env create -p .conda/scan -f envs/environment.yml
    export SCAN_ENV=$PWD/.conda/scan          # minimap2 and python on the PATH
    ./run.sh config/h5n1_ha_fusion_peptide.conf results/h5n1_ha_fusion_peptide

A single step, or several, after the output directory:

    ./run.sh config/h5n1_ha_fusion_peptide.conf results/h5n1_ha_fusion_peptide measure report

The fetch takes about three minutes, the measure step a few minutes per run.
Records and reads are downloaded into `<output>/work` and removed after use;
`removed_downloads.tsv` in the output lists what was fetched and removed.

## Configuration

`config/*.conf` are shell variable files:

| variable | meaning |
|---|---|
| `QUERY` | NCBI nucleotide query |
| `MOTIF`, `GROUP` | regular expression over the translation, and its capture group holding the residue |
| `VARIANT`, `WILDTYPE` | residues of the variant and of the wild type |
| `CONTROL` | accession of a record known to carry the variant |
| `PLATFORM` | empty for all, or `ILLUMINA` or `OXFORD_NANOPORE`: restricts the records (by the sequencing technology in their GenBank comment), the runs and the measured runs |
| `SITE_OFFSET`, `WINDOW` | the primer site starts `SITE_OFFSET` nt before the codon; read starts within `WINDOW` nt of it count as at the site |
| `EXTRA_PROJECTS` | projects whose runs are also searched for an isolate-name match, though no record names them |
| `MEASURE_TABLE` | runs to measure |
| `SCREEN_FROM` | output directory of another run whose records and screen are reused |

`config/h5n1_ha_fusion_peptide.conf` is the all-platform run;
`config/h5n1_ha_nanopore.conf` is the same question restricted to Nanopore,
reusing the records and the screen of the first.

`config/measure_runs.tsv` lists, per run to measure: the run, the record it is
mapped to (its own record where one carries the variant, otherwise a record at
the same site), the platform, the number of reads to take from each file, and
a group name the report uses as a heading.

## Output

Per run, in `results/<name>/`:

| file | content |
|---|---|
| `report.md` | the generated report: query and date, screen tally and control, how much of the set each linkage path reaches, projects, measured runs, downloads removed |
| `query.tsv`, `tally.tsv` | the query, date and counts; records per residue |
| `screen.tsv` | the records that are not wild type: residue, frame, codon position, codon |
| `links.tsv`, `runs.tsv`, `record_runs.tsv` | the links of each variant record; the runs of their projects; the join between them |
| `measured_runs.tsv`, `measured/` | the runs measured, one summary and codon table each |

## Layout

    run.sh           steps, in order
    config/          run configurations and the table of runs to measure
    scripts/         one script per step (ncbi.py holds the shared E-utilities and ENA calls)
    envs/            environment of the study
    results/         output of the runs described in the reports
