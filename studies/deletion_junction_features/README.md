# Deletion junction features

Many trimmed reads carry an internal deletion. They could come from
deletion-containing viral genomes, or be made during amplification: by
template switching of the reverse transcriptase or the polymerase, by
recombination between the conserved termini, or as library chimeras.
Only a laboratory control can tell the two apart. This evaluation
measures, from the reads alone, three features of the deletion
junctions that bear on the question, each against a null:

1. **Recurrence.** Is the same junction found in other samples, other
   runs, and other libraries of the same isolate?
2. **Microhomology.** Do the two breakpoints of a junction share a short
   stretch of sequence?
3. **Primer proximity.** How close is each breakpoint to an internal
   priming site of its sample, or to a terminal primer?

Nothing is mapped and flucut is not run: the junctions come from the
per-read tables of the mapping check (`eval-tools/amplicon-classifier`, `eval-tools/predictions-eval`), the priming sites
from `read_classification_vs_mapping`. About an hour for 100 samples
(`JOBS` samples at a time).

## Run

```bash
code/studies/deletion_junction_features/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/deletion_junction_features/inhouse_nanopore
```

| step | what it does |
|---|---|
| `samples` | `results/samples.tsv`: the samples, their isolates, and the paths of their inputs |
| `extract` | the amplicons with a deletion, from each per-read table (`work/read_junctions/`; samples already extracted are skipped) |
| `junctions` | the junctions of each sample with their features and nulls (`results/by_sample/`, `work/`), the recurrence, the library pairs and `junctions.tsv.gz` |
| `summary` | the three distributions against their nulls, and `feature_summary.tsv` |
| `figures` | `results/figures/` |
| `provenance` | `results/provenance.tsv`: the builds of the mapping check behind the per-read tables, the reference sets and the site tables, with checksums |

`settings.yaml` gives the tolerances, the thresholds of the priming
sites, the proximal distance, the null draws and the seed. Every table is
sorted, so two runs give identical files.

## What the dataset must give

`samples.tsv`, one row per sample:

| column | |
|---|---|
| `sample` | required |
| `classifier_dir` | required: the classifier folder of the sample, with `classifier_summary.json` (whose `inputs.references` names the reference set the reads were mapped to) and `reads.tsv.gz` |
| `irma_uncut_dir` | required: IRMA on the trimmed reads with the deletion reads left whole. Its consensus gives the sample's bases for the microhomology, and only this assembly keeps the reads whose junction is measured; the default arm cuts them at the junction |
| `run`, `barcode` | the sequencing run (a sample without one is a run of its own) and the barcode |
| `mixed_with` | another virus the sample holds: such samples are also left out of a second summary of the recurrence |

`isolates.tsv` (optional): the isolates of each sample (the first field
of `isolate`, up to `|`, names it). Samples sharing an isolate are
libraries of the same isolate.

Resources: `internal_sites` and `recurrent_sites`, the internal priming
sites of the mapping per sample and merged over the samples
(`internal_sites.tsv` and `recurrent_sites.tsv` of
`read_classification_vs_mapping`).

## How the features are measured

**Junctions.** the mapping check maps every read and writes, for each
amplicon with a deletion of 100 bases or more, the deleted interval of the
reference (1-based, inclusive). In a stretch the two flanks share, it
places the junction at the left end, so the same junction gets the same
coordinates in every read. Within a sample and reference, intervals whose
two ends are both within `cluster_tolerance` bases of a more frequent
interval are one junction (the most frequent interval gives its
coordinates). The breakpoints are the last base kept before the deletion
(L) and the first kept after it (R).

**Microhomology** is the number of bases by which the deletion can be
moved, left or right, without changing the read: the two flanks share that
stretch. It is measured on the record the mapping check mapped to, given
the bases of the sample's consensus (aligned bases are replaced,
positions are kept). The value does not depend on where in the shared
stretch the gap was placed. Null: the left breakpoint of the junction
paired with the right breakpoint of another junction of the same sample
and reference.

**Primer proximity.** The distance from each breakpoint to the nearest
internal priming site of the sample, and to the terminal primers (the end
of the Uni12 terminus for L, the start of the Uni13 terminus for R). A
priming site is a site of the mapping with at least `site_min_reads` reads
where the template under the primer differs from the primer at no more
than `site_max_mismatches` bases: sites with more mismatches are amplicons
that begin with a primer joined to a position it cannot have annealed to
(`feature_summary.tsv` counts those that lie at a breakpoint). A
junction is **primer-proximal** if a breakpoint lies within
`proximal_distance` bases of a priming site of its sample or of a
terminal primer. Two nulls: the same deletion length placed at random
along the record (both flanks at least 30 bases), and the breakpoints
kept with the priming sites of another sample.

**Recurrence.** Breakpoints are put on one record per segment (the record
chosen most often; another record is aligned to it, and keeps its own frame
below 80% identity). A junction with at least `recurrence_min_reads`
reads recurs in another sample if that sample has such a junction whose
two breakpoints are both within `recurrence_tolerance` bases. Counted:
other samples, other runs, other samples of the same run, other libraries
of the same isolate, and other isolates in other runs (independent
libraries). Within a run, recurrence can also come from reads assigned to
the wrong barcode, so only the last count is independent. Null: per
segment, the left and right breakpoints of all junctions are pooled and
paired at random, each sample keeping its number of junctions. The
recurrence at the other tolerances is given for comparison: the denser
the junctions, the more often random pairs of breakpoints recur at a
wide tolerance. For each pair of libraries, the share of junctions, and of
junction reads, the two have in common (mean of both directions).

Nulls are drawn `null_draws` times per junction (with at least
`table_min_reads` reads), from a generator seeded with `seed` and the
sample's name.

## Results

| file | content |
|---|---|
| `samples.tsv` | the samples: run, barcode, isolates, `mixed_with`, the paths of their inputs and the reference set |
| `junctions.tsv.gz` | one row per junction with at least `table_min_reads` reads: sample, run, isolate, segment, record, deleted interval, breakpoints, reads, microhomology, distances to the priming sites and the terminal primers, `primer_proximal`, frame coordinates, recurrence counts (-1: too few reads, not counted) |
| `by_sample/junctions/<sample>.tsv.gz` | every junction of the sample with its features (`/` of the sample name is a directory) |
| `by_sample/read_junctions/<sample>.tsv.gz` | the junction of each deleted interval of each read |
| `feature_summary.tsv` | counts and shares of the junctions and of their nulls |
| `microhomology_distribution.tsv` | junctions by microhomology length, observed and null |
| `proximity_distribution.tsv` | junctions by distance to the nearest priming site and to the terminal primers, observed and nulls |
| `recurrence_distribution.tsv` | junctions by the number of other runs, independent libraries and samples of the same run in which they recur, observed and null |
| `library_pairs.tsv`, `library_pair_summary.tsv` | junctions and junction reads shared by each pair of libraries, by type of pair |
| `figures/` | `microhomology`, `primer_proximity`, `recurrence` (PDF and PNG) |
| `provenance.tsv` | the builds and files behind the inputs |

`work/` holds the extracted deletion amplicons, the nulls and the
records with each sample's bases; it can be removed and made again.

## Limits

- Recurrence within a run is confounded with reads assigned to the wrong
  barcode, and libraries of the same isolate may share the RT-PCR
  product; neither is known from the reads.
- Microhomology is measured on the sample's consensus, which is not the
  sequence of every molecule; a mismatch next to a breakpoint shortens
  the measured stretch.

## Scripts

| script | role |
|---|---|
| `scripts/junction_samples.py` | `samples.tsv` from the dataset |
| `scripts/extract_read_junctions.sh` | the amplicons with a deletion of one per-read table |
| `scripts/build_junctions.py` | the junctions of each sample, their features and nulls |
| `scripts/junction_tables.py` | frames, recurrence, library pairs, `junctions.tsv.gz` |
| `scripts/feature_summary.py` | the distributions and `feature_summary.tsv` |
| `scripts/junction_figures.py` | the figures |
| `scripts/junction_provenance.py` | `provenance.tsv` |
| `scripts/junction_measures.py`, `junction_sequences.py`, `junction_files.py` | the measures, sequences and shared file handling; the microhomology and the recurrence matching are those of `deletion_reads.junctions` (eval-tools/deletion-reads) |

Tests: `make test` in `code/studies`.
