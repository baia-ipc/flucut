# Which reads are deletion reads

These scripts measure how flucut decides that a read carries an internal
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

## Scripts

| Script | What it does |
|---|---|
| `build-diagnostics.sh` | flucut at a commit, with the diagnostics |
| `classify-reads.sh` | that flucut on one FASTQ file: each read's category, and the diagnostic lines |
| `make_deletion_genomes.py` | genomes with a deletion of each given length in every segment, flanks of at least 200 bases |
| `simulate-ladder.sh` | reads of those genomes and of the complete genomes at several error rates, then `classify-reads.sh` |
| `score_rules.py` | each simulated read's class against its origin (`full_`, `di_`), today and under each rule |
| `run-diagnostics.sh` | the diagnostic flucut on every sample of a dataset (`datasets/<dataset>/samples.tsv`) |
| `junction_census.py` | junctions by segment and gap, per sample with the share of spanning reads carrying them, and the reads each rule adds |
| `junction_microhomology.py`, `junction_recurrence.py` | microhomology and recurrence in other runs, by deletion length |
| `indel_shortfall.py` | how much shorter than their distance real reads without a deletion are, by segment and identity (per-read tables of amplicon-classifier) |
| `search_work.py` | reads sent to the junction search and alignment cells, counted (independent of the machine's load) |
| `time-builds.sh` | flucut builds timed against each other, as the timings of the comparison of trimmers |
| `run-dip-simulation-arms.sh` | the arms of the DI simulation (`studies/consensus_by_deletion_handling` on `datasets/simulated_nanopore_di_mixtures`) for some of its samples with another flucut |

Each script states its usage and output columns at its top.

## Example

```bash
B=benchmark/deletion_reads
R=/home/baia/prj/flucut/results/deletion_reads
$B/build-diagnostics.sh . <commit> /tmp/flucut-diag
$B/simulate-ladder.sh genomes $R/simulated_ladder/tuning 21 <genome.fasta>...
$B/simulate-ladder.sh samples $R/simulated_ladder/tuning 22
$B/simulate-ladder.sh run $R/simulated_ladder/tuning /tmp/flucut-diag/bin/flucut 10
python3 -I $B/score_rules.py <samples.tsv> scores --rules present,70:80:0.3
$B/run-diagnostics.sh /tmp/flucut-diag/bin/flucut <dataset samples.tsv> \
    $R/<dataset>/junction_diagnostics 8
python3 -I $B/junction_census.py $R/<dataset>/junction_diagnostics \
    <dataset samples.tsv> $R/<dataset>/census <flucut reference FASTA>... \
    --rules 70:80
```

`<samples.tsv>` of `score_rules.py`: sample, dir, truth, and any columns to
carry (genome, deletion, error_rate). `simulate-ladder.sh` needs `PY`, a
Python with pandas; the other scripts need only the standard library.
