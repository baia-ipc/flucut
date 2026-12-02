# Primer starts by mapping

Where were the reads that begin with a primer primed? This evaluation
finds them without flucut's own primer search: the raw reads are mapped
with minimap2, and a read starts with a primer when its first bases, as
sequenced, hold the template part of a primer of the scheme (the
conserved terminus and the bases after it, read from
`metadata/primers.yaml`) with at most 2 mismatches after at most 3 other
bases. The 5' end of the read on the reference makes the start terminal
(within 20 bases of the segment end) or internal. It measures:

- **internal priming**: internal positions where at least 10 reads start
  with a primer; there the bases the starting reads carry over the primer
  are set against the majority base of the reads spanning the site. A
  position where the starting reads carry the primer's base and the
  spanning reads another is a primer-derived base (as at the I351K site of
  influenza A); a site where they agree is a primer-like stretch of the
  template. On fragmented reads any position is a read start, so the
  starts at a site are set against the median at the positions around it;
- **segment ends primed by another pair**: at each segment end, the share
  of the reads starting at the terminus with the primer of another
  segment's pair;
- **flucut's sites beside them**: the internal priming sites flucut
  reports at the same place (its position is the first base after the
  primer, within 3 bases).

The primer test knows the primers of influenza B (the dataset's `virus`
must be `B`); the thresholds are constants of `scripts/primer_starts.py`.

## Run

```bash
code/studies/primer_starts_by_mapping/run.sh \
    code/datasets/dipscan_surveillance_runs/dataset.yaml \
    results/studies/primer_starts_by_mapping/dipscan_surveillance_runs
```

| step | what it does |
|---|---|
| `trim` | flucut with the sample's `flucut_options`: the references it chooses and the sites it reports |
| `map` | the raw reads of both files, each read on its own, mapped with `minimap2 -ax sr` to the eight references flucut chose for the first read file (`scripts/chosen_references.py`), sorted and indexed |
| `starts` | `scripts/primer_starts.py` and `scripts/terminal_pairs.py` |
| `sites` | `scripts/compare_sites.py` |

## What the dataset must give

`samples.tsv`: `sample`, `reads_1`, `reads_2` and optionally
`flucut_options`; `virus: B`.

## Results

| file | content |
|---|---|
| `flucut_runs.tsv`, `flucut_segments.tsv`, `flucut_internal_sites.tsv` | what flucut reports (see `trimmed_consensus`) |
| `primer_starts.tsv` | reads with a primer start by sample, segment, end, terminal or internal, and whether the primer is one of the segment's own pair |
| `primer_terminal_bases.tsv` | at each segment end, the three commonest primer sequences the terminal reads carry, and the primer each is closest to |
| `primer_internal_sites.tsv` | internal positions with at least 10 primer starts |
| `primer_site_bases.tsv` | at those sites, per position of the primer: the primer's base, the majority base of the starting reads and of the spanning reads, with counts |
| `terminal_pairs.tsv` | per segment end: reads starting at the terminus with the own pair's primer and with another pair's, and the share of the other |
| `internal_sites.tsv` | per site: the primer-derived positions and bases, the residues they would change in the main reading frame, their largest share of the reads at the position, and the reads flucut reports there |

The column `run` of the tables names the sample.
