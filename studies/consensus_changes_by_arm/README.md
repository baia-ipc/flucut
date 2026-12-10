# Consensus changes by arm

flucut's default run changes the IRMA consensus at some positions. Two
things it does can cause that: it removes the primer bases written into
the reads of internally primed amplicons, and it cuts the reads with an
internal deletion at the junction. This evaluation tells which of the two
a change belongs to, from two more runs of flucut (the *arms*), each doing
one of the two things and nothing else:

| arm | flucut options added |
|---|---|
| `internal-primers-only` | `--internal-primers remove --deletions keep --chimeras keep --tails keep --adapters none -m 1` |
| `deletions-only` | `--internal-primers keep --deletions cut --chimeras keep --tails keep --adapters none -m 1` |

IRMA is run on the reads of each arm, and its consensus is compared with
that of IRMA on the raw reads, as the default run's is (the pair
`trimming`). The arms are made by [sample-runner](../../eval-tools/sample-runner/README.md)
(`pipeline: arms:` in the dataset file); their reads are in
`processed/flucut-<arm>/`, their IRMA runs in `processed/IRMA/flucut-<arm>/`
and their comparisons in `analyses/consensus-tables/IRMA-flucut-<arm>/`.

A change of the default run (the same segment, position in the consensus
of the raw reads, call before and call after) is attributed to

- `internal priming` if the arm that only removes internal primers makes it
  and the other does not;
- `deletion cutting` in the opposite case;
- `both` if both arms make it;
- `neither` if no arm does: something else the default run does (the
  adapters, the reads cut as chimeras, the tails), or IRMA's own variation
  between two runs.

The changes an arm makes which the default run does not are listed apart
(`arm_only_changes.tsv`). Nothing is trimmed, mapped or assembled here.

## Run

```bash
code/studies/consensus_changes_by_arm/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/consensus_changes_by_arm/inhouse_nanopore

code/studies/consensus_changes_by_arm/run.sh \
    code/datasets/public_nanopore_runs/dataset.yaml \
    results/studies/consensus_changes_by_arm/public_nanopore_runs
```

| step | what it does |
|---|---|
| `support` | `results/support_changes.tsv`: the positions where the consensus of the raw reads has a base (or an ambiguity code) and that of the default run, or of an arm, has N. The tables of changes do not list them (too few reads on one side); the table by site counts them as ambiguity codes. The IRMA runs are compared again here, without the reads |
| `attribute` | `results/attributed_changes.tsv`: a row for each change of the default run, with the call, the residue, the cause the reads show and the attribution; `arm_only_changes.tsv`; `samples_without_tables.tsv` |
| `summary` | the changes counted by attribution and kind (`attribution_by_kind.tsv`), by gene (`attribution_by_gene.tsv`), and those only of an arm (`arm_only_by_kind.tsv`) |
| `table` | the changes the arm removing the internal primers also makes, by site and kind of change: `table_by_site.tsv` and `table_by_site.md` (below), and the changes of each group by attribution (`attribution_by_group.tsv`) |
| `events` | `results/indel_events.tsv`, `polymerase_frames.tsv`: the insertions and deletions between the consensus of the raw reads and that of the `deletions-only` arm, of every length (aligned as in the tables of changes; only the columns the tables list), and, for the three polymerase segments of influenza A, the longest open reading frame of each consensus and its state (`intact`: at least 98% of the residues of the protein; `short`: the consensus is shorter than 98% of the coding sequence; `frame broken`: long enough, with a frameshift or a stop codon) |
| `counts` | `results/deletions_*.tsv`, the changes of the `deletions-only` arm counted by group: `totals`, `by_location` (the positions next to a deleted region, a run of 10 or more alignment columns where one consensus has bases and the other a gap, elsewhere in a segment with one, or in a segment without), `by_gene`, `by_sample` (every sample, by class), `regions`, `event_counts` (by length, frame and homopolymer of four bases or more), `frame_counts`, `codons` and `codons_by_gene` (residues that change, and how many lie within 150 residues of an end of the protein), `substitutions` (the share of the arm's base among the reads of each assembly), `markers`, `markers_by_group` (what each consensus reads), and `positions` (the changed positions one by one, with their residue and effect) |
| `errors` | the differences of the `deletions-only` arm sorted into the errors that deletion reads cause in the consensus of the raw reads: `region lost` (the segment's raw consensus lacks a deleted region that the cut consensus has), `flank bases` (within 20 columns of a junction of the classifier: reads aligned across it; also a position that the cut reads turn into N, which falls below the consensus support of IRMA only once the reads are taken out that the aligner places at another column in the cut run, on the other side of a junction that fewer than 20 reads support, from `part_depth.tsv`), `short parts and clipping` (neither of these, in a stretch covered by at least 20 parts of cut reads shorter than the minimum read length of IRMA, from the `short_parts` of the classifier summary, or a position that the cut reads turn into N, which falls below the consensus support of IRMA once the reads in such parts and those whose base is soft-clipped in the alignment of the cut reads are taken out, from `part_depth.tsv`: the assembler does not count their bases as depth), `flucut junction trimming` (a position that the cut reads turn into N, which falls below the consensus support of IRMA only once the reads whose base flucut removed, the short end piece of a read cut at two junctions, are taken out as well) and `not at a junction` (none of these). `results/error_positions.tsv` (every changed position), `error_events.tsv` (every insertion and deletion, with the frame and stop codon it gives when applied alone to the cut consensus, `protein_effect.py`), `error_samples.tsv`, and the counts `errors_by_kind.tsv`, `errors_by_residue.tsv`, `errors_by_effect.tsv`, `errors_by_gene.tsv`, `errors_by_subtype.tsv` |
| `part_depth` | not in the default steps; run `errors`, `part_depth`, then `errors` again, which uses it. `results/part_depth.tsv`: for each position that the cut reads turn into N and that is not at a junction, the reads of the IRMA run of the raw reads that carry the base of the raw consensus there, followed to the part of the cut reads that contains it: those in a part shorter than the minimum read length of IRMA (`short_part`), those whose base is soft-clipped in the alignment of the cut reads (`clipped`), those kept, those whose base flucut removed (`removed`: no part of the read contains it), those aligned at another column of the consensus than the position has in the cut run (`elsewhere`) and those whose part is not in the alignment (`unplaced`); `kept` counts only those at the same column, with the consensus support of IRMA (`floor`). Needs the BAMs of both IRMA runs and the reads of the arm. `part_depth.py`, `--jobs` samples at a time |
| `split_reads` | not in the default steps. For a dataset without a classifier folder (the Illumina runs): `results/split_read_junctions.tsv`, the junctions at the changed positions found from the reads that end there with a soft-clipped tail of 30 bases or more that maps 80 or more bases away on the same segment (groups of at least 20 reads). Run `errors`, `split_reads`, then `errors` again, which uses them |
| `allele_weight` | not in the default steps (it reads the classifier's table of every read, and takes minutes on `JOBS` processors). Tests whether the weight of the deletion reads in the depth explains the changed positions: at each changed position and at 30 unchanged control positions of each segment, the bases of the reads that the classifier calls `deletion` and of all other reads in the IRMA alignment of the raw reads, and the call of IRMA's rule (an N below 50 agreeing reads, a code for a base from a share of 0.20) from the reads without a deletion. `results/allele_weight_positions.tsv`, `allele_weight_summary.tsv`. Needs the classifier folder of the raw reads: Nanopore datasets only. Over several machines: `allele_weight.py --shard i/n`, then `--merge` |
| `priming` | `results/priming_sites.tsv`, `priming_depth.tsv`, read from the `flucut_summary.json` of the `internal-primers-only` arm (nothing is run again): the internal priming sites flucut reports on the reference it chose for each segment, and for each segment the mean depth and the share of it that comes from internally primed reads; `deletion_depth.tsv`, the same from the `deletions-only` arm: the mean depth of each segment and the share that comes from reads with an internal deletion |
| `site` | run apart, on datasets of influenza A: `site_outcomes.tsv`, the residue of each site of `settings.yaml` (`sites`: HA 351 and 374, PA 488 to 490) before and after the default run, for each sample, with the outcome: `fixed` (the fixing of internal priming makes the change and the residue changes), `same residue`, `no call` (an N in the codon), `not internal priming` (the default run changes the site, but the arm does not) or `unchanged` |
| `check` | run apart, on the samples that also have the check arms (below): `check_by_change.tsv` and `check_by_sample.tsv` |

The dataset gives `sample`, `consensus_dir` and `flucut_dir` for each sample, and optionally `group` (the tables
of the default run, in a directory named `IRMA-flucut-default`).
`settings.yaml` names the pair and the two arms.

The length from which a gap run is a deleted region is 10 columns; the
dataset can name another for an arm (`pipeline: long_indel:` in its
`dataset.yaml`, read by sample-runner and by this study; see
[dataset.md](../../eval-tools/sample-runner/docs/dataset.md)). The datasets give
1000 for `internal-primers-only`, so that every gap run there counts as a
changed position.

## The minimum read length of IRMA

`scripts/run_irma_min_len.sh <processed_dir> <irma> <min_len> <run>/<barcode>...`
assembles the cut reads of the `deletions-only` arm again with another
`MIN_LEN` (the other parameters are those of FLU-minion), into
`IRMA/flucut-deletions-only-min-len-<min_len>/`. A large sample starts one
alignment process for each chunk of reads, so run a few samples of up to a
few hundred thousand cut reads at a time. `scripts/min_len_effect.py`
compares the consensus of each length with that of the raw reads and gives,
by class of `error_positions.tsv`, how many changed positions are no longer
changed (and how many new ones appear).

## The table by site

`table` counts as internal priming the changes of the default run that the
arm `internal-primers-only` also makes (attribution `internal priming` or
`both`), except the insertions and deletions: the primer writes bases, not
gaps. The samples are put into the groups of `settings.yaml` by the value
of their column `group`. A row is a site, written `<template residue><number>
<residue read>` (HA I351K: the trimmed consensus reads I, the untrimmed K;
PB1 K586K: the codon changes, the residue does not; `?` where the trimmed
call is N and the template is unknown), and below it the codon changes at
it, untrimmed to trimmed. The columns are the kinds of change (a base
changed, an ambiguity code replaced by a base, a base by an ambiguity code
or N, an ambiguity code by another), the differences (changed positions),
the sequences (sample and segment) and the samples or runs they lie in,
and how many of the changes the deletion arm makes too (`both`: not
attributed to one of the two). `with_primer_evidence` in the table counts
the changes where the reads of the position also show the primer's base at
an internal priming site of the mapping (column `cause`); it needs the
classification, which paired reads do not have.

## The checks

Five more arms of `inhouse_nanopore` are run on two small samples
(`20220629_Influenza_Run_39_Porechop/barcode32`,
`20220222_Influenza_Run_21_porechop/barcode31`), each doing one other
thing the default run does, and one doing none:

| arm | flucut options added |
|---|---|
| `control` | `--internal-primers keep --deletions keep --chimeras keep --tails keep --adapters none -m 1` (the reads are the input's) |
| `tails-only` | the control with `--tails remove` |
| `chimeras-only` | the control with `--chimeras cut` |
| `adapters-only` | the control with `--adapters nb,rbk,lsk` |
| `length-only` | the control with `-m 50` |

The changes of the control arm are IRMA's own: a different run on the
same reads. `check_by_change.tsv` gives for each change of the default run
the arms that make it, `check_by_sample.tsv` the counts per sample.

## All datasets in one table

`results/studies/consensus_changes_by_arm/all_datasets/table_by_site.md` is
made from the `table_by_site.tsv` of each dataset:

```
cd scripts
python format_table.py <out.md> <inhouse>/results/table_by_site.tsv \
    <public_nanopore>/results/table_by_site.tsv \
    <public_illumina>/results/table_by_site.tsv \
    <public_flub>/results/table_by_site.tsv
```


## Internal priming sites of several datasets

`pool_priming.py` puts the `priming` tables of several datasets together
(here the three of influenza A) for the figure of internal priming:

```
python scripts/pool_priming.py results/studies/consensus_changes_by_arm/all_datasets \
    <inhouse>/results <public_nanopore>/results <public_illumina>/results
```

It writes `priming_recurrent_sites.tsv` (a site is the same in two samples
when it lies on the same segment and end at most 5 bases apart; a sample
carries it when at least 10 reads begin there), `priming_depth.tsv` and
`priming_samples.tsv`.

## Deletion changes of several datasets

`pool_deletions.py` puts the tables of the `deletions-only` arm of several datasets
together (here the three of influenza A) for the figure of internal deletions:

```
python scripts/pool_deletions.py results/studies/consensus_changes_by_arm/all_datasets \
    <inhouse>/results <public_nanopore>/results <public_illumina>/results
```

It writes `deletion_samples.tsv`, `deletion_depth.tsv`, `deletions_regions.tsv`,
`deletions_markers.tsv` and `deletions_positions.tsv` (the changed positions, each with
the error it belongs to, from `error_positions.tsv`). From the positions it writes
`deletions_stretches.tsv` and `deletions_common_stretches.tsv` (`stretches.py`): the
changed positions of a sample on a segment, of one error, at most 10 bases apart are one
stretch, the effect of one deletion; stretches of different samples that overlap are one
common stretch, with the samples split by their most consequential effect on the protein.
The per-dataset `deletions_positions.tsv`, `error_positions.tsv` and `deletion_depth.tsv`
come from the `counts`, `errors` and `priming` steps; nothing is mapped, trimmed or
assembled again.
