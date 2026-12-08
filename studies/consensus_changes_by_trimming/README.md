# Consensus changes by trimming

Trimming the primers from the reads of a run can change the consensus
that IRMA assembles from them. This evaluation finds every position
where the consensus of the trimmed reads differs from that of the
untrimmed reads, for each way of trimming (an *arm*), and gathers at
each position the evidence that internal priming causes the change:
the Uni12 primer annealing inside a segment, so that the first bases of
the reads that start there are the primer's and not the template's.

If a change is caused by internal priming, then

- many untrimmed reads start at the site, and those reads carry the base
  of the primer at the position, while the reads that run through it
  carry the base of the template;
- flucut reports an internal priming site there;
- the template at the site is close to the primer;
- the other genomes at hand carry the base of the trimmed consensus.

Nothing is trimmed, mapped or assembled: the evaluation reads the
trimmed reads, their mappings to the records and the IRMA runs that the
dataset gives. The records are the isolate's GenBank records where the
dataset has them; for a run without deposited records, the consensus of
the untrimmed reads takes their place (below). About five minutes for
three runs of Nanopore reads; Illumina runs take longer (the whole-genome
scan reads every mapped base).

## Run

```bash
code/studies/consensus_changes_by_trimming/run.sh \
    code/datasets/public_h5n1_runs/dataset.yaml \
    results/studies/consensus_changes_by_trimming/public_h5n1_runs

code/studies/consensus_changes_by_trimming/run.sh \
    code/datasets/public_runs_consensus_changes/dataset.yaml \
    results/studies/consensus_changes_by_trimming/public_runs_consensus_changes
```

| step | what it does |
|---|---|
| `consensus` | the positions where an arm's consensus differs from the untrimmed one, the residues that change, and each consensus against the isolate's records |
| `read_groups` | the untrimmed reads over each position, by where their amplicon starts, and the base each carries |
| `flucut` | the internal priming sites flucut reports near each position, and how it classes the reads there |
| `primer` | the left primer against the consensus around each position and against the start of the reads at each site; the base of the other genomes |
| `pileup` | the positions of the whole genome where trimming changes the share of a base, with their read groups |
| `summary` | one row per position with the counts of all of the above |
| `counts` | runs and positions changed, by platform and influenza virus (`change_counts.tsv`) |

`settings.yaml` names the trimmed arm of the per-position tables, the
windows, the primer's tail and the thresholds of the whole-genome scan.

## What the dataset must give

`samples.tsv`, one row per run:

| column | |
|---|---|
| `sample` | the run |
| `isolate_path` | the records the reads are mapped to (coding sequences, one per segment, `segment <n>` in the title): the GenBank records of the isolate, or the consensus of the untrimmed reads |
| `trimmings_dir` | for `untrimmed` and each arm: `<arm>.fastq.gz`, `<arm>.bam` (the reads mapped to the isolate's records, indexed) and `irma_<arm>/` (IRMA, with `A_<gene>.fasta` or `B_<gene>.fasta`); for the flucut arms also `<arm>/flucut_summary.json` |
| `records` | optional: `consensus` if the records are the run's own consensus (`isolate`, the default, if they are the isolate's) |
| `<arm>_fastq_path`, `<arm>_bam_path`, `<arm>_irma_dir`, `<arm>_summary_path` | instead of `trimmings_dir`, or beside it: the file itself, for `untrimmed` and each arm; a column wins over the layout of `trimmings_dir` |

and the resources:

| resource | |
|---|---|
| `trimmings` | a table of the arms: `arm`, `program` and, for flucut, `references`: `isolate` if it was given the isolate's records, or the name of the resource holding the references it was given (empty: none). A flucut arm given the isolate's records has read tags on the coordinates of the alignments; without one, `flucut_site_reads.tsv` and `read_prefix_primer_errors.tsv` are empty and the whole-genome scan compares the untrimmed reads with those of the `trimmed_arm` |
| `left_primer` | FASTA of the forms of the primer at the left (5') end of the amplicons |
| `complete_genome` | optional: a complete genome of another isolate, whose base at each position is also given |
| other resources | the reference sets named in `references` |

## Results

| file | content |
|---|---|
| `consensus_differences.tsv` | each position where an arm's consensus differs from the untrimmed one: type (sub, del, ins), residue, the base of the record, of the untrimmed and the trimmed consensus, how many arms differ there |
| `protein_differences.tsv` | the residues that differ between the translated consensus of the untrimmed reads and of the arms |
| `consensus_vs_record.tsv` | edit distance of each consensus from the closest record of the isolate, by segment |
| `read_groups.tsv` | the untrimmed reads over each position: the start group (amplicon starting at most W bases upstream, or at the position) and the through group, by window, strand and base |
| `start_offsets.tsv` | the same reads by the offset of their start from the position |
| `flucut_reported_sites.tsv` | for each flucut arm given references, the reported site closest to each position, on the record's coordinates, with the index of the position in the primer |
| `flucut_site_reads.tsv` | the reads over each position by flucut's class of their left end (internal, with the primer over the position or not; terminal; unknown) and base |
| `site_primer_similarity.tsv` | errors of the best match of the primer around each position, in the untrimmed and the trimmed consensus, and whether each carries the primer's base |
| `read_prefix_primer_errors.tsv` | errors of the primer at the start of the reads flucut places at each site, against terminal reads as the control |
| `other_isolates.tsv` | the base at each substitution in the isolates of the other runs and in the complete genome |
| `pileup_changes.tsv` | positions of the whole genome where trimming shifts the share of a base, `read_groups_pileup_positions.tsv` their read groups |
| `summary_by_position.tsv` | one row per position with the counts of all of the above |
| `change_counts.tsv` | per platform and influenza virus (and all runs): runs, runs with a changed position, positions (by type), positions with the primer base as evidence, positions under a site flucut reports, missense changes, positions at codon 351 of HA (`scripts/change_counts.py` lists the definitions) |

## The consensus as the record

For runs without deposited records, the consensus of the IRMA run on
the untrimmed reads is the record: the reads of every arm are mapped to
it (the amended consensus is masked to N where the depth is low, and
cannot serve). The consensus of the untrimmed reads is then at distance 0
from its own record, so `consensus_vs_record.tsv` shows only how far the
trimmed consensus has moved; the runs whose column `records` is
`consensus` are not compared with other genomes (without runs that have
deposited records, `other_isolates.tsv` is empty and the summary says
`NA`); and the sites flucut reports are put on the
record by locating their probe in it. A dataset says which it gives by
`isolate_path` (see `code/datasets/public_runs_consensus_changes`).

Positions are 1-based on the untrimmed consensus, which is collinear
with the isolate's record when the record was made from the untrimmed
reads; the `consensus` step reports on its log a consensus that is not.

## How the reads are grouped

The Uni12 end of an amplicon is its left end on the plus strand of the
segment, whatever the strand of the read: for a plus-strand read it is
the start of the read, for a minus-strand read its end. For a position
p, a read of the untrimmed run is in the *start* group if the left end L
of its primary alignment lies at most W bases upstream of p, or at p
(p - W <= L <= p), and in the *through* group if L < p - W. Each group
is counted by the base the read carries at p (the primary alignment
decides; secondary and supplementary alignments are ignored). The first
window is the main one: the primer is 12 bases long, and the larger
windows show how much the counts depend on it. Rows are given for
plus-strand reads, minus-strand reads and both.

## Limits

- The left end of a read is the start of its alignment, so a few bases
  of primer or tail may be clipped or misaligned.
- flucut does not write the error count of a primer match, only the
  primer's name: the errors in `site_primer_similarity.tsv` and
  `read_prefix_primer_errors.tsv` are computed here with edlib.

## Scripts

| script | role |
|---|---|
| `scripts/trimmed_runs.py` | the runs and arms of the dataset, the settings, FASTA, tags, translation |
| `scripts/consensus_differences.py`, `protein_differences.py`, `consensus_vs_record.py` | the `consensus` step |
| `scripts/read_groups.py` | the read groups (`read_groups`, `pileup`) |
| `scripts/flucut_reported_sites.py`, `flucut_site_reads.py` | the `flucut` step |
| `scripts/site_primer_similarity.py`, `read_prefix_primer_errors.py`, `other_isolates.py` | the `primer` step |
| `scripts/pileup_changes.py` | the whole-genome scan |
| `scripts/summary_by_position.py` | `summary_by_position.tsv` |
| `scripts/change_counts.py` | `change_counts.tsv` |

Tests: `make test` in `code/studies`.
