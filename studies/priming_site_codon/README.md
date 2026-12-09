# Priming site codon

A primer that anneals inside a segment writes its own bases into the
reads that start there. Where the template differs from the primer, the
untrimmed reads then carry the primer's codon, and so can the consensus
assembled from them. This evaluation measures this at one such site
(for influenza A: the Uni12 site in the fusion peptide of the H5
haemagglutinin, where the primer writes AAA over the template's ATA),
run by run:

- **the codon in the reads, by class**: the reads whose 5' end lies at
  the site (*primed*) and those that run through it from further
  upstream (*spanning*), counted by the codon they carry, before and
  after trimming;
- **the read starts at the site**, against the read starts elsewhere on
  the reference: on a fragmented library reads start everywhere, so a
  start at the site is evidence of priming only where starts are rarer
  elsewhere;
- **the codon of the IRMA consensus** assembled from the untrimmed reads
  and from the reads flucut wrote.

flucut is not run and nothing is assembled: the evaluation maps the
untrimmed and the trimmed reads the dataset gives (minimap2) and reads
the IRMA runs the dataset gives. About two minutes for 52 runs
(four mappings at a time, of four threads each).

## Run

```bash
code/studies/priming_site_codon/run.sh \
    code/datasets/public_protocol_runs/dataset.yaml \
    results/studies/priming_site_codon/public_protocol_runs
```

| step | what it does |
|---|---|
| `map` | the untrimmed and the trimmed reads of each sample mapped to the reference of the site with its codon masked, the codon counted by read class and strand (`site-codon` of amplicon-classifier; `work/counts/`, `results/site_reads.tsv`) |
| `consensus` | the codon in the consensus of the IRMA runs on the untrimmed reads, on the reads flucut wrote and on the reads of flucut with only the internal primers removed (`results/consensus_codon.tsv`), and IRMA's subtype (`results/irma_subtype.tsv`) |
| `tables` | `results/site_codon_by_run.tsv`, `results/site_codon_summary.tsv` |
| `figure` | `results/site_codon_by_run.svg` |

`THREADS` (per minimap2) and `JOBS` (mappings at once) set the
parallelism. A finished count file of `work/counts/` is replaced only
when its step is run again.

## What the dataset must give

`samples.tsv`, one row per run:

| column | |
|---|---|
| `sample`, `platform` | the run, and `nanopore` or `illumina` (the minimap2 preset of the settings) |
| `reads_1` | the reads as sequenced: a FASTQ file, or a directory of them; `reads_2` for the second reads of a pair |
| `flucut_dir` | flucut's output: the trimmed reads, named as the files of `reads_1` and `reads_2`, or, where `reads_1` is a directory, its one or two FASTQ files |
| `irma_untrimmed_dir`, `irma_dir` | IRMA on the untrimmed reads and on the reads flucut wrote; the run on the reads of flucut with only the internal primers removed is read from the same path with `flucut-default` replaced by `flucut-internal-primers-only` |
| other columns | written beside each run as the setting `labels` says |

and the resources:

| resource | |
|---|---|
| `site_reference` | FASTA of one reference holding the site, its codon in the frame of the sequence |
| `priming_site` | YAML: `codon_start` and `site_start` (1-based on the reference: the first base of the codon, and of the bases the primer's 3' end anneals to), `site_length`, `primer` (optional: the primer as it anneals at the site, IUPAC codes allowed), `primer_codon`, `template_codon`, and `segment` (the IRMA gene of the reference, e.g. `HA`) |

## How the reads are classed

Every primary alignment covering the three bases of the codon is
classed by where the amplicon begins: the leftmost aligned base, on
either strand (a plus-strand read starts at the site, a minus-strand
read of the same amplicon ends there):

- **begins at the site**: the leftmost aligned base lies at most
  `primed_window` bases from the first base of the site. With the
  `primer` of the site (below) such a read is told apart by the bases it
  carries where the primer and the reference differ outside the codon:
  **primed** (the primer's bases), **fragment_start** (the reference's:
  a piece of template that begins there by chance), and, kept out of
  both, **primed_unreached** (the read reaches no such base) and
  **primed_mixed**. Without a primer every such read is *primed*;
- **spanning**: otherwise, if the read has at least `spanning_flank`
  aligned bases on each side of the codon.

Its codon is the three read bases aligned to the codon (`indel` where a
deletion falls inside it). The codon of the reference is masked to NNN,
so that the aligner favours neither the template's codon nor the
primer's.

The read starts are counted in windows of `2 * primed_window + 1`
bases: the window centred on the site, and the median of the windows
tiled over the reference.

## How the codon is found in a consensus

The consensus of the site's segment is translated in three frames and
searched for the protein motif of the reference around the site's
residue (`motif_before` residues before it, `motif_after` after, the
residue itself left open). Where the primer's bases have replaced more
than the codon, the frame shifts at the site and the motif is lost: the
codon is then located by the template downstream of it (`anchor_gap`
bases after the codon, `anchor_length` bases long), which the primer
does not reach, provided the bases in the gap are the reference's.

## Results

| file | content |
|---|---|
| `site_reads.tsv` | per sample and read set (`untrimmed`, `trimmed`): the reads of each class by codon and strand; rows of class `background`: the mapped reads, the read starts in the window of the site and the median window |
| `consensus_codon.tsv` | per sample and assembly: the consensus record, residue, codon and bases over the site, and how the codon was found (`protein motif`, `downstream template`); where none was found, the record column says why |
| `irma_subtype.tsv` | the subtype in the names of the consensus files of the untrimmed assembly (`-`: no HA or NA consensus) |
| `site_codon_by_run.tsv` | one row per run: the labels, the primed reads and those with the primer's codon, the fragment starts, the reads not told apart (`primed_unreached_reads`, `primed_mixed_reads`), the spanning reads and those with the template's codon (with the shares in percent), the primed reads left after trimming, the read starts at the site, the median window and their ratio, and the consensus codon before trimming, after trimming and after removing only the internal primers |
| `site_codon_summary.tsv` | the runs grouped by each column of `group_by`: pooled reads and shares, and how many runs' consensus went from the primer's codon to the template's, stayed the same, changed otherwise, or has no codon in one of the two assemblies |
| `site_codon_by_run.svg` | the two shares of every run, grouped by `figure_group`; a run with no read in a class is marked rather than drawn as zero |

## Scripts

| script | role |
|---|---|
| `scripts/site_lib.py` | the dataset, the settings, the site and how its codon is found |
| `scripts/site_positions.py` | the reference of the site and its positions, for `site-codon` |
| `scripts/consensus_codon.py`, `scripts/irma_subtype.py` | the `consensus` step |
| `scripts/site_table.py`, `scripts/site_summary.py` | the `tables` step |
| `scripts/site_figure.py` | the figure |

Tests: `make test` in `code/studies`.
