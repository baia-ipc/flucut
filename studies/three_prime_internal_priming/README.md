# Internal priming at the 3' end

The primers that start reverse transcription can anneal inside a segment
as well as at its end. When a 3' primer anneals inside, the reads that
start there carry the primer's bases in place of the template's, and the
consensus of an assembly can take them up. This evaluation measures, on
a dataset processed with and without flucut:

- **the 3' sites on the consensus**: each 3' internal priming site that
  `read_classification_vs_mapping` lists (on the reference the classifier
  mapped to) is carried to the coordinates of the sample's IRMA consensus
  without trimming, by aligning the reference to the consensus;
- **the consensus changes at a site**: the positions where trimming changes
  the consensus (`consensus_changes_by_trimming`) that lie between 15
  bases before and 25 bases after a site, the footprint of the primer with
  a margin, with the reads that start, end and cross there;
- **the recurrent sites**: the sites beyond the terminal window found
  in at least 50 samples or in at least 1,000 reads. At each, in the
  untrimmed IRMA alignment of the five samples with most reads, the base
  counts over 14 positions from the site of the reads that end there with
  a primer, against the reads that span it, with the call IRMA would make
  on each, the fit of the primer to the template (mismatches in all, in
  each half, in the last four bases) and the share of the end reads with a
  soft-clip of more than 3 bases;
- **the I351K site**: the 3' sites near the haemagglutinin residue 351.

## Run

```bash
code/studies/three_prime_internal_priming/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/three_prime_internal_priming/inhouse_nanopore
```

| step | what it does |
|---|---|
| `map` | the 3' sites on the consensus and the consensus changes at a site: `sites_3p_mapped.tsv`, `consensus_changes_near_3p_sites.tsv`, `overlap_summary.tsv` |
| `pileup` | the pileups at the recurrent sites: `recurrent_3p_*.tsv` (`JOBS` samples at a time) |

flucut is not run: the evaluation reads what the dataset's processing
left (see `eval-tools/sample-runner`).

## What the dataset must give

`samples.tsv`: `sample`, `irma_untrimmed_dir` (the IRMA run without
trimming: `A_<gene>*.fasta` and `.bam` of each segment) and
`classifier_dir` (the classifier's folder with `reads.tsv.gz`,
`classifier_summary.json` and `references.fasta`, the records the reads
were mapped to and on whose coordinates the sites lie; the primers'
sequences are read from the summary). The resources:

- `listed_sites`: the table `results/sites/listed_sites.tsv` of
  `read_classification_vs_mapping`;
- `consensus_changes`: the consensus positions that differ between the
  arms of each pair (`pair` `trimming` is used).

Tables are read with the segment name `NA` kept as text.

The near and far places of a site are not typed here: the terminal window
(10 bases) and the labels of the `place` column (`within 10 bases of the
terminus`, `beyond 10 bases`) are those of
`read_classification_vs_mapping/scripts/site_distribution.py`, imported by
`scripts/site_places.py`, and the output item
`changes_at_a_site_beyond_10_bases_with_end_reads` is named from the same
window. A run stops with a message when no 3' site has the far label, when
no site is placed on a consensus, or when no consensus change lies at a
site.

## Results

In `results/`:

- `sites_3p_mapped.tsv`: the 3' sites with `irma_pos`, their position on the
  consensus;
- `consensus_changes_near_3p_sites.tsv`: each trimming change at a site,
  with the site (`site_position`, `dist_from_site`, `site_place`,
  `site_reads_mapping`);
- `overlap_summary.tsv`: `item`, `value`: the counts of sites and changes
  and the sites near I351K;
- `recurrent_3p_sites_summary.tsv`: one row per recurrent site, with its
  samples and reads, primer, template and mismatch profile, and the
  summary of the pileups (`any_pos_diff_call`: positions where the end
  reads and the spanning reads get another call; `max_diff_frac`: the
  largest excess of other bases in the end reads);
- `recurrent_3p_site_samples.tsv`: one row per site and sample examined;
- `recurrent_3p_pileups.tsv`: the base counts (`end_counts`, `through_counts`)
  at each position from the site.

## Tests

```bash
cd code/studies && make test
```
