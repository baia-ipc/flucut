# Public runs: the consensus changes by trimming

The 82 public runs of `code/datasets/public_runs_irma`, as input of
`code/studies/consensus_changes_by_trimming`: for each run, the IRMA
consensus of the untrimmed reads and of the reads flucut wrote (flucut
with its default options), and the reads of both mapped to a record.

**The record is the sample's own consensus.** These runs have no
deposited isolate records. The reads of both arms are mapped to the
consensus of the IRMA run on the untrimmed reads (`<virus>_<gene>.fasta`,
one sequence per segment), which takes the place of the isolate's records.
The amended consensus (`amended_consensus/`) is not used: IRMA masks it to
N over most of the segment where the depth is low (82 of the 752 segments
of these runs), which no reads can be mapped to or compared with. The
positions are those of the untrimmed consensus. Two things follow:

- the consensus of the untrimmed reads is at distance 0 from its own
  record, and the consensus of the trimmed reads is as far from it as the
  trimming moves it;
- the evidence of the other genomes (`other_isolates.tsv`) is limited to
  the runs that have deposited records, which are compared with each
  other. None of these runs has any (`records` is `consensus` for all of
  them), so that table is empty and `summary_by_position.tsv` says `NA`.

Without a flucut arm on the coordinates of the records, the classes flucut
gives the reads at each position (`flucut_site_reads.tsv`) and the primer
at the start of the reads at flucut's sites
(`read_prefix_primer_errors.tsv`) are empty: the tags of the reads name
a position on flucut's built-in reference, not on the record. The sites
flucut reports (`flucut_reported_sites.tsv`) are put on the record by
locating the probe of each site in it.

The primer is the Uni12 primer (`references/public_h5n1_runs/uni12.fasta`)
for every run, including the influenza B runs, for which its evidence is
not interpreted.

## Where the files are

Nothing is copied except the records. Paths are written from the data root:

| what | where |
|---|---|
| the reads | `datasets/public_runs/readsets/<run>/` |
| the reads of flucut, its summary | `processed/flucut-default/raw/public_runs/<run>/` |
| IRMA on the untrimmed reads | `processed/IRMA/raw/public_runs/<run>/` |
| IRMA on the reads of flucut | `processed/IRMA/flucut-default/public_runs/<run>/` |
| the records of each run | `references/untrimmed_consensus_records/public_runs/<run>.fasta` |
| the reads mapped to the records | `processed/minimap2-consensus-references/{raw,flucut-default}/public_runs/<run>/{untrimmed,flucut}.bam` |

The flucut builds of the runs are in
`code/datasets/public_runs_irma/flucut_builds.tsv`.

## samples.tsv (one row per run)

| column | meaning |
|---|---|
| `sample` | the SRA run |
| `platform`, `project`, `protocol` | as in `public_runs_irma` |
| `reads_1`, `reads_2` | the reads as downloaded |
| `flucut_dir` | what flucut wrote |
| `isolate_path` | the records of the run (its consensus on the untrimmed reads) |
| `records` | `consensus`: the records are the run's own consensus |
| `untrimmed_irma_dir`, `flucut_irma_dir` | IRMA on the untrimmed reads and on the reads of flucut |
| `untrimmed_bam_path`, `flucut_bam_path` | the reads of each arm mapped to the records |
| `flucut_summary_path` | flucut's summary of the run |

## Resources

| name | file | content |
|---|---|---|
| `trimmings` | `trimmings.tsv` | the arm: flucut with default options and its reference set |
| `left_primer` | `references/public_h5n1_runs/uni12.fasta` | the two forms of Uni12 |
| `flucut_references` | `references/flucut_builtin_references/flu-ab-references-v3-v1-and-v5-v1.fasta` | the built-in reference sets v3-v1 (builds 0.1) and v5-v1 (the 0.7 build) together |

## Making the records and the mappings

From the root of the data tree, with minimap2 and samtools:

```bash
python3 code/datasets/public_runs_consensus_changes/processing/make_records.py \
    code/datasets/public_runs_consensus_changes/samples.tsv \
    --v3 references/flucut_builtin_references/flu-ab-references-v3-v1.fasta \
    --v5 references/flucut_builtin_references/flu-ab-references-v5-v1.fasta \
    --references references/flucut_builtin_references/flu-ab-references-v3-v1-and-v5-v1.fasta
python3 code/datasets/public_runs_consensus_changes/processing/map_reads.py \
    code/datasets/public_runs_consensus_changes/samples.tsv \
    tools/benchmark-programs/minimap2 tools/benchmark-programs/samtools --jobs 1 --threads 3
```

Nanopore reads are mapped with `-ax map-ont`, Illumina read pairs with
`-ax sr`; both mates go into one file. A mapping already made is kept.
