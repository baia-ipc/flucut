# Consensus correction

`irma-before-after correct` corrects the consensus of an IRMA run column
by column from the classes of the reads it was built from. The IRMA run
is not changed: the corrected run is written beside it, with a table of
every column changed or flagged and the evidence for it.

## When to use it

On a sample with many reads carrying an internal deletion (defective
interfering, DI, genomes), assembled by IRMA from the reads flucut wrote
with `--deletions cut` (the default: each DI read is written as its two
flanks, `<read>_j1`, `<read>_j2`). Cutting removes the junction errors,
but two kinds of error remain where the DI reads outnumber the full
genomes:

- **the allele bias**: where the DI genomes carry another allele than
  the full genomes, their flanks outvote them;
- **flank ends inside a homopolymer**: a flank that stops inside a run
  of equal bases supports every column of the run, whatever its length
  (in NA, one extra C ends the frame).

The correction lets the 5′ terminal reads decide such columns. Without DI
reads it changes nothing.

## Running it

    ./irma-before-after correct -c classifier/sample1 -o corrected \
        -f trimmed/sample1.fastq.gz irma_runs/sample1_flucut_IRMA

- `-c`: the output of amplicon-classifier for the sample: the class of
  every read (required);
- `-f`: the reads flucut wrote (optional), only to count, among the reads
  IRMA aligns across a gap, those flucut placed on no segment;
- `--min-full 30`: the 5′ terminal reads needed to decide a column;
- `--dry-run`: write the tables, not the corrected consensus.

Output, in `corrected/sample1_flucut_IRMA_corrected/`:

| file | content |
|---|---|
| `amended_consensus/<run>_<n>.fa`, `A_<gene>*.fasta` | the corrected consensus, laid out as an IRMA run so that readers of IRMA runs read it |
| `corrections.tsv` | one line per column changed or flagged |
| `segments.tsv` | per segment: the region where DI reads can be, the columns in it with fewer 5′ terminal reads than the floor, the columns changed and flagged, the N before and after |
| `correction.json` | the settings used (`min_full` among them), the counts, the reads not found in the classification, the reads with a long gap |

## The rule

1. **Classes**, from amplicon-classifier's per-read table, by the name
   IRMA gives a read: **DI reads** are those the mapping calls
   `deletion` (at least `--min-deletion` bases of the reference missing
   between two aligned parts of one template, 80 by default, the floor
   flucut uses), whole or as flanks; **5′ terminal reads** are `terminal_5p` (a
   primer at the 5′ end, at the terminus; the 3′ end may be missing); the rest
   are the other reads. A read flucut split takes the class of its
   amplicon; a read written whole with several amplicons takes the class
   of its one amplicon on that segment, and is "rest" if it has several
   there.
2. **Long gaps.** A read that IRMA aligns with a gap of 20 bases or more
   covers none of the gap's columns (neither a base nor a deletion
   there) and keeps its class: below 80 bases a gap cannot be told from
   a deletion of the genotype (the neuraminidase stalk, 60 bases, is in
   most NA amplicons). These reads are counted in `correction.json`
   (`gapped_reads`), by class, and, with `-f`, those flucut placed on no
   segment (`unplaced_amplicon`, `unplaced_fragment`).
3. **Calls.** Each class is called at each column of IRMA's consensus
   as IRMA's FLU-minion module calls one: a deletion or an insertion only
   where 75% of its reads carry it, otherwise the majority base.
4. **Where.** Only where a DI read can be: from the segment start to the
   start of its last junction, and from the end of its first junction to
   the segment end (a junction: at least 20 flanks ending or starting at
   a cut within 10 columns).
5. **Decide.**
   - The DI reads and the 5′ terminal reads make the same call: IRMA's call
     is kept.
   - They differ, and at least `--min-full` 5′ terminal reads cover the
     column: the 5′ terminal reads' call. A mixed-base code only from 50
     5′ terminal reads, for the bases at 20% or more, and never added where
     their majority is IRMA's own base.
   - They differ, and fewer 5′ terminal reads cover it: IRMA's call is kept
     and the column is **flagged**: the call rests on DI reads. Not N:
     their base is still the most likely one. A column IRMA masked stays
     N.

## The table of changed and flagged columns

`corrections.tsv`, one line per column:

| column | content |
|---|---|
| `gene`, `column` | the segment and the column of IRMA's plain consensus (1-based) |
| `plain`, `consensus` | the base of the plain consensus, and IRMA's amended call |
| `corrected` | the call written; `+<bases>` for an insertion |
| `majority_di`, `majority_full` | the call of each class |
| `di_depth`, `full_depth` | the reads of each class at the column |
| `alleles_di`, `alleles_full` | the counts of A, C, G, T and deletions (`-`) of each class |
| `decision` | `changed`, `insertion changed`, or `flagged: DI reads only` |
| `reason` | the decision in words, with the floor used |

## Why 30 5′ terminal reads

`--min-full` (30 by default) is the number of 5′ terminal reads needed to
decide a column, and 50 are needed for a mixed-base code. The reasoning
behind them is about how a majority behaves on a sample of reads.

Draw n reads from the 5′ terminal reads of a column and compare their
majority with the call of all of them. At a column without a real
minority, the chance that the majority is wrong falls steeply as n
grows and then reaches a floor, below which more reads change little;
homopolymers and older chemistries reach that floor at a greater depth
than other columns. The default is set where this chance stops falling
with depth, so that a column decided from the 5′ terminal reads is decided
by reads that are enough for it.

At a column with a real minority of 20% or more, no depth is safe: the
chance of a wrong majority is set by the minority and not by the depth.
That is why a mixed-base code needs a higher count than a plain call,
and is only written for the bases at 20% or more.

How the chance of a wrong majority falls with depth, per kind of
column, is measured in `results/studies/consensus_by_deletion_handling/`, and
the study is described in
`manuscript-preparatory-work/study-result-summaries/consensus_correction_by_read_class.md` of the
project.

## Limits

- Influenza A only, as amplicon-classifier.
- It needs the reads cut by flucut (`--deletions cut`): without flanks
  no junction is found and nothing is decided.
- Where the 5′ terminal reads are fewer than the floor (often in the
  polymerase segments) it can only flag.
