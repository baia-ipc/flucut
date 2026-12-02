# Public runs of known protocol

52 public influenza A runs chosen so that the amplification primers, the
flow-cell chemistry and the platform differ, from six BioProjects:
Nanopore runs of three tailed-primer protocols (MBTuni, Opti, universal)
on the same ten samples, R10.4.1 runs, random cDNA runs, and Illumina
runs (paired). How they were chosen, and what their deposits state and
do not state, is in `selection/README.md`.

The reads are those of `datasets/public_runs/readsets/<run>/`, with
the download date in `download_date.txt` beside them. flucut's output
is in `processed/flucut-default/raw/public_runs/<run>/`, IRMA on the
trimmed reads in `processed/IRMA/flucut-default/public_runs/<run>/`,
and IRMA on the reads as downloaded in
`processed/IRMA/raw/public_runs/<run>/`.

## samples.tsv

| column | meaning |
|---|---|
| `sample` | the SRA run |
| `platform` | `nanopore` or `illumina` |
| `project` | the BioProject |
| `protocol` | the protocol (the `arm_or_role` of `selection/manifest.tsv`) |
| `primer_scheme` | the scheme of influenza A of the protocol as flucut names it: `mbt` (MBTuni), `opti` (Opti), `uni-inf` (universal); `none` for random cDNA (no universal primer); `-` where the deposit does not state the primers |
| `flucut_options` | `-p illumina` for the Illumina runs |
| `sample_label` | the sample name of the deposit |
| `reads_1`, `reads_2` | the reads (`reads_2` for the second reads of a pair) |
| `biosample`, `strain` | the BioSample of the run, and the strain name of the deposited haemagglutinin |
| `ha_accession`, `deposited_ha_path` | the haemagglutinin the depositing laboratory published for the same sample, in `deposited_ha/` (7 of the 52 runs have one) |
| `deposited_ha_note` | why a run has none, or where the sample name and the deposited strain name disagree |
| `instrument` | the sequencing instrument |
| `primers` | the primers as the deposit or its publication names them (`not established` where neither does) |
| `chemistry`, `basecaller` | the flow cell and the basecaller, where the deposit or its publication states them (`not stated`; `-`: Illumina) |
| `spots` | the spots (reads, or read pairs) of the run in SRA |
| `flucut_dir` | flucut with no options other than `flucut_options`, on the reads: its reports and the trimmed reads |
| `irma_untrimmed_dir`, `irma_dir` | IRMA on the reads as downloaded, and on the reads flucut wrote |

`instrument`, `primers`, `chemistry`, `basecaller` and `spots` are taken
from `selection/runs.tsv`, which gives the source of each value.

## The priming site

`site/` holds the internal priming site of the universal primer Uni12
in the H5 haemagglutinin, as the resources `site_reference` (the
haemagglutinin PX279898.1) and `priming_site` (where the site and its
codon are on it, and the codons of the primer and of the template), for
the evaluation `priming_site_codon`.

## Processing

`processing/` holds the scripts that make the processed outputs (they
read the programs of `code/benchmark/env.sh`):

- `irma_untrimmed.sh`: IRMA 1.4.0 on the reads as downloaded
  (`FLU-minion` for Nanopore, `FLU` for Illumina);
- `flucut_irma.sh`: flucut on each run (with `-p illumina` for the
  Illumina runs), then IRMA on the reads it wrote.

Both read `samples.tsv` for each run's reads and for the directories
its outputs belong in, and skip a step already done, so they can be run
again after new runs are added. Run them from the root of the data
tree, with `FLUCUT` and `IRMA` set.

The outputs were made on 2026-11-28 with flucut f7cd0172
(`processing/flucut.commit`); every `flucut_summary.json` names the
build in its command line. To process the runs with another
build, run flucut and IRMA again into new directories and point
`flucut_dir` and `irma_dir` at them; the untrimmed IRMA runs do not
depend on flucut.

## The deposited haemagglutinins

`fetch_deposited_ha.py` asks the ENA portal which BioSample each run
belongs to, asks nuccore which nucleotide records were deposited under
that BioSample, takes the segment 4 record where there is exactly one,
and writes it to `deposited_ha/<accession>.fasta`. Nothing is taken from
the literature: the strain names used for checking come from the database
records themselves. The records on disk were fetched on 2026-11-28
(`fetch_deposited_ha.log`); the two runs added to the set afterwards have
not been searched for one.
