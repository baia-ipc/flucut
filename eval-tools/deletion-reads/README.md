# deletion-reads

Which reads are deletion reads. These scripts measure how flucut decides that a read carries an internal
deletion, and score rules for that decision against simulated reads of
known origin and against real reads.

flucut searches a read for a junction when its template is shorter than
the distance between its ends by at least a floor, and accepts the
junction when it leaves enough bases of the reference out and its flanks
fit the reference (`src/seq/reads/junction.h`). A rule here is `F:G:T`:
the search floor F, the smallest junction G, the largest share T of flank
bases that may differ from the reference.

## One diagnostic run, every rule

`build-diagnostics.sh` builds flucut at a commit with
`junction-diagnostics.patch`: the reads written are those of the commit,
and every read at least 15 bases short of its distance is also searched,
with one line per read (length, distance, gap, differences, bases
aligned, flanks), accepted or not. Every rule with a floor of 15 or more
is then scored from these lines without running flucut again; a flucut
built with a rule gives the classes the scoring predicts, read for read.

## Install

    mamba env create -f environment.yml
    conda activate deletion-reads

The diagnostics build flucut with `make`; `census` and `score-rules` read
the category names of `../predictions-eval`.

## Scripts and commands

The shell scripts are run from this directory; the Python tools are
commands of `deletion-reads <command>` (`deletion-reads -h` lists them).

| Script | What it does |
|---|---|
| `build-diagnostics.sh` | flucut at a commit, with the diagnostics |
| `classify-reads.sh` | that flucut on one FASTQ file: each read's category, and the diagnostic lines |
| `deletion-reads make-genomes` | genomes with a deletion of each given length in every segment, flanks of at least 200 bases |
| `simulate-ladder.sh` | reads of those genomes and of the complete genomes at several error rates, then `classify-reads.sh` |
| `deletion-reads score-rules` | each simulated read's class against its origin (`full_`, `di_`), today and under each rule |
| `run-diagnostics.sh` | the diagnostic flucut on every sample of a dataset (`datasets/<dataset>/samples.tsv`; paired Illumina runs through the optional `reads_2` and `flucut_options` columns) |
| `deletion-reads genotype-match` | which recurrent junctions of a census the literature table `metadata/genotype_deletions.yaml` describes, by type, segment and length; junctions pooled over samples |
| `deletion-reads summarize-ladder` | the share of simulated reads each rule calls deletion reads, by deletion length and error rate, and the false calls on complete genomes |
| `deletion-reads census` | junctions by segment and gap, per sample with the share of spanning reads carrying them, and the reads each rule adds |
| `deletion-reads microhomology`, `deletion-reads recurrence` | microhomology and recurrence in other runs, by deletion length, from the junctions of a census (`--max-share` leaves out the junctions the sample carries in most of its spanning reads: its own differences from the reference); the measures are those of `deletion_reads.junctions`, which the study `deletion_junction_features` uses too |
| `deletion-reads indel-shortfall` | how much shorter than their distance real reads without a deletion are, by segment and identity (per-read tables of amplicon-classifier) |
| `deletion-reads search-work` | reads sent to the junction search and alignment cells, counted (independent of the machine's load) |

Each script states its usage and output columns at its top.

## Example

```bash
B=eval-tools/deletion-reads
R=/home/baia/prj/flucut/results/benchmarks/deletion_reads
$B/build-diagnostics.sh . <commit> /tmp/flucut-diag
$B/simulate-ladder.sh genomes $R/simulated_ladder/tuning 21 <genome.fasta>...
$B/simulate-ladder.sh samples $R/simulated_ladder/tuning 22
$B/simulate-ladder.sh run $R/simulated_ladder/tuning /tmp/flucut-diag/bin/flucut 10
python3 -I $B/deletion-reads score-rules <samples.tsv> scores --rules present,70:80:0.3
$B/run-diagnostics.sh /tmp/flucut-diag/bin/flucut <dataset samples.tsv> \
    $R/<dataset>/junction_diagnostics 8
python3 -I $B/deletion-reads census $R/<dataset>/junction_diagnostics \
    <dataset samples.tsv> $R/<dataset>/census <flucut reference FASTA>... \
    --rules 70:80
```

`<samples.tsv>` of `deletion-reads score-rules`: sample, dir, truth, and any columns to
carry (genome, deletion, error_rate). `simulate-ladder.sh` needs `PY`, a
Python with pandas; the other scripts need only the standard library.

## Where the floor lies

Deletions a virus carries (a short neuraminidase stalk, a truncated NS1)
give a clean junction in every read of the sample and are not deletions
of single reads. The floor keeps them out of the deletion reads. The
literature table `metadata/genotype_deletions.yaml` lists what is
described: natural deletions are at most 60 bases in NA (the H5N1 stalk;
81 and 102 bases only after passage in poultry) and at most 39 in NS,
and 6 or 9 bases in influenza B HA. No natural genomic deletion was
found for PB2, PB1, PA, NP, M or influenza B NA and NS.

The rule keeps its thresholds (search from 70 bases, junction from 80),
the same for every segment. The reasoning for the floor: a floor at or
below the length of a genotype deletion makes some reads of a sample
that carries one count as deletion reads, while a floor above it calls
none; well below the length of such a deletion the junction of a read
cannot be told from the genotype's. A lower floor for NS and the other
segments (the proposal of 40) would find deletions of 40 to 79 bases,
but would leave less than one base of margin to the 39-base NS deletion
described for H7N9, and the deletion reads it would add are few next to
those of 80 bases or more. A table by segment is therefore not kept.
The floors are measured on a ladder of simulated genomes held back from
the choice, including an H5N1 isolate with a 59-base NA stalk deletion
(`simulated_ladder/genotype_floor` in the results of `deletion_reads`),
and on the junction census of the public datasets.

## Tests

    python -m pytest tests
