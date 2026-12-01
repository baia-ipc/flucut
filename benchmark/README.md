# Trimmer benchmark and public runs, measured with one build of flucut

The measurements of `code/benchmark` (flucut against other primer
trimmers on simulated reads, and flucut on four public sequencing
runs), run on 2026-11-27 with one build of flucut, with every output
kept. The results are described in `code/benchmark/RESULTS.md` (entry
of 2026-11-27) and summarised in `code/benchmark/COMPARISON.md`.

## Programs

| program | version | where |
|---|---|---|
| flucut | 0.1, commit d26b9b1f7123811891e698cb9c61151bbf8bcee4, built with `make` (gcc 13.3.0) from a clean clone | `bin/flucut` |
| built-in references of flucut | `flu-ab-references-v3-v1.fasta`, 168 records | copy in `reads/flucut_builtin_references/` |
| IRMA | 1.4.0, with IRMA-core 0.11.0, IRMA-viz 0.2.2, LABEL 0.7.1 | `/home/virology/users/jurre/software/irma-v1.4.0/flu-amd/IRMA`, through `bin/irma` |
| IRMA-core trimmer | 0.11.0 | the one of IRMA |
| samtools, minimap2 | 1.21, 2.29-r1283 | those of IRMA |
| cutadapt | 4.9 | conda environment `qiime2-metagenome-2024.5` |
| BBDuk | BBTools 39.81 | conda environment `bioinfo` |
| Porechop_ABI | 0.5.1 | conda environment `porechop_abi` (bioconda) |
| Barbell | 0.3.3 | conda environment `barbell` (bioconda) |
| Python, edlib | 3.13.18, 1.3.9 | conda environment `flucut-posthoc` |
| dorado | not installed, no conda package: not run | |

`env.sh` sets the variables the benchmark scripts expect; the entries
of `bin/` are the programs or two-line launchers of them. `bin/irma`
runs IRMA at low priority, with at most `NSLOTS` cores (default 4) and
its working files in `/dev/shm`.

## How it was run

    ./run_simulated.sh             # simulated reads: all tools, IRMA
    ./run_timings.sh <scratch dir> # time and memory (nothing else running)
    ./run_public.sh                # the four public runs
    ./make_tables.sh               # tables/*.tsv from the outputs

Each of the three run scripts lists every command; the scripts they
call are in `code/benchmark` (their usage is in their first lines).
Machine: 2 x Intel Xeon Gold 6154 (64 cores), shared; the timed
commands were confined to 4 processors (`MEASURE_CPUS=2-5`), while
other users' jobs ran on the others (`timings/machine.txt`).

## Contents

| directory | content |
|---|---|
| `simulated/genome` | the genome of the simulations (`make-genome.sh`) |
| `simulated/sim*` | the simulated reads with their truth: 4% errors (`sim`), with barcodes, 1 to 12% errors, with joined amplicons |
| `simulated/tools`, `tools_barcoded` | every tool on the reads without and with barcodes: trimmed reads, IRMA runs, `reads.tsv`, `consensus.tsv`, `site.tsv` |
| `simulated/irma_checks` | flucut in its configurations, IRMA with and without the elongation |
| `simulated/low_coverage` | 10, 20 and 40 reads per segment, three seeds |
| `simulated/flucut_options` | flucut alone, by its options, on each set of reads |
| `timings` | `speed.tsv` of each of three repetitions (32,000 reads, without and with barcodes), `run_scale.tsv` (1,129,506 reads) |
| `reads/<accession>` | the downloaded runs (ENA) and the GenBank segments of their isolates; `h5n1_complete_segments`: QB222556-QB222563 |
| `public_runs/<accession>` | trimmed reads of each tool, flucut reports, mappings, IRMA runs, `speed.tsv`, `bases.tsv`, `codons.tsv`, `consensus.tsv` |
| `tables` | the result tables, as TSV |
| `logs` | the logs of every step, and of the build |

## Tables

| table | content |
|---|---|
| `simulated_reads.tsv` | read-level scores of every tool, both sets |
| `simulated_consensus.tsv`, `simulated_consensus_by_segment.tsv` | IRMA consensus against the truth, and the codon of the site |
| `irma_checks_consensus_by_segment.tsv`, `irma_checks_codon.tsv` | the same for the configurations of flucut |
| `low_coverage.tsv` | low coverage |
| `flucut_options.tsv`, `flucut_auto_errors.tsv` | flucut by its options; the error rate measured by `-e auto` and the value chosen |
| `speed_32000_reads.tsv`, `speed_run_scale.tsv` | time and memory |
| `public_read_origins.tsv`, `public_internal_sites.tsv` | 5' read ends by origin, and the largest internal priming sites, of each flucut run with references |
| `public_codons.tsv`, `public_site_reads.tsv` | the codon of the site in the mapped reads of each tool, by where the reads start |
| `public_consensus.tsv`, `public_bases.tsv`, `public_speed.tsv` | IRMA consensus against that of the untrimmed reads; reads and bases written; time and memory of the trimming |
