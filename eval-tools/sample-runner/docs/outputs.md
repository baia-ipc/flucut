# Steps and outputs

The runner works in the directory holding the output directory `<out>`,
so the paths the outputs record are relative to it
(`<out>/<sample>/...`). In the tables below, `S` is `<out>/<sample>` and
`N` the sample's name with `_` for `/`.

## The steps of a sample

| step | runs | done when this exists |
|---|---|---|
| `raw_reads` | joins the raw reads into one file (removed when no step needs it any more) | `S/reads/N.fastq.gz` |
| `flucut` | flucut on the raw reads; first writes `S/flucut/flucut_build.json`, the build that runs | `S/flucut/flucut_summary.json`, finished |
| `irma_no_flucut` | IRMA on the raw reads | `S/irma/N_IRMA/` |
| `irma_flucut` | IRMA on the reads flucut wrote | `S/irma/N_flucut_IRMA/` |
| `references` | `choose-references`: one reference per segment for this sample, from the reference set | `S/alignments/references.json` |
| `alignments` | minimap2 of the raw reads to those references, kept as `alignments.bam` beside `references.fasta` (`amplicon-classifier --only-align`) | `S/alignments/alignments.json` |
| `classifier` | amplicon-classifier from the kept alignments | `S/classifier/classifier_report.html` |
| `irma_comparison` | irma-before-after compare, before = `N_IRMA`, after = `N_flucut_IRMA` | `S/irma_comparison/irma_report.html` |
| `predictions` | predictions-eval with flucut's reads and summary, and `-i` the IRMA comparison | `S/predictions/predictions_report.html` |
| `site` | the codon of `pipeline: site:` in both IRMA runs | `S/site/<gene>_site.tsv` |
| `consensus_changes` | the whole-genome comparison of the consensus | `S/consensus/segments.tsv` |

For each arm of the dataset file ([dataset.md](dataset.md)) a sample has
the steps `flucut_<arm>`, `irma_<arm>` (done when the IRMA folder exists)
and `consensus_<arm>` (done when `segments.tsv` exists), after `irma_flucut`
and after `consensus_changes` respectively.

flucut runs first on every sample (it is fast and gives the number of
reads), then the other steps, the largest samples first. A failed step
stops its sample only; its log says why.

IRMA's settings file `<out>/irma_config.sh` (written by the runner)
sends its working files to `irma_tmpdir`. Samples are locked in
`<out>/locks/`, so that runners on several machines share them. Every
output is written under a temporary name holding the host and process,
then renamed. The kept alignments are reused while their record
(minimap2's version and options, the reads, the references) still
matches; they take about 0.9 GB per million nanopore reads.

## The site table

One row per IRMA run (`no_flucut`, `flucut`): the codon and residue in
the plain (`consensus_codon`, `consensus_aa`) and in the amended
consensus (`codon`, `aa`: what IRMA reports; empty where it masks the
codon with N), the motif, a `status`, the median and mean depth of the
gene and the depth at the codon, the reads at the codon by codon, those
starting at the primer (`primer_start`, `primer_start_<codon>`), the
share of each counted codon (`fraction_<residue>`), and `origin`:
`primer` when at least half of the reads at the codon start at the
primer.

## The whole-genome comparison

The consensus of two IRMA runs of the sample are aligned segment by
segment, and every column is read from the amended consensus of both.
Pairs: `trimming` (raw reads against flucut's reads, compared here) and,
when the dataset gives it, `deletion_reads` (flucut's reads against its
5' terminal reads only, the positions taken from the comparison the
dataset names).

| file | content |
|---|---|
| `changes.tsv` | one row per changed position (`base_changed`, `mixed_changed`): depth and alleles of both runs, the residue and its codons (below), what the change does to the protein, the marker it lies on, the internal priming site of the mapping there, and for `trimming` the reads behind it (primed near it or running through it) with a `verdict` and a `cause` |
| `segments.tsv` | per pair and segment: the reference amplicon-classifier chose (`reference`) and the record its residues are numbered on (`numbered_on`), lengths and counts by class (`base_changed`, `mixed_changed`, `low_depth`, `long_gap`, `segment_end`, `plain_only`) |
| `markers.tsv` | per pair and marker of flucut's table: its value before and after |
| `marker_reads.tsv` | per run and residue marker: the residues the reads carry |

The codons of a change are read on the coding sequence of the
reference amplicon-classifier chose for the segment. That reference
differs between samples, and so would its residue numbers: an H5 HA
whose cleavage site is one residue longer (RERRRRKR against REKRRKR)
would move every residue after the site by one. With the setting
`residue_numbering` ([dataset.md](dataset.md)), the residues are
therefore numbered on the record of that set whose protein aligns best
to the chosen one, counted from its Met. A residue the numbering record
lacks takes the number before it with a letter (`340a`). Without the
setting, the residues are those of the chosen reference.

## The collected tables (`collect`)

`collect` reads the site and consensus files of each sample where the
samples table puts them (`site_dir`, `consensus_dir`; by default
`S/site/` and `S/consensus/`). It reads everything before it writes:
if no sample has a site table (when the settings name a site), or no
sample has been compared, it stops with a message naming the directory
it looked in, and leaves the tables as they are.

In `<out>/tables/`, each sorted, so that two collections of the same
outputs give the same files:

| file | content |
|---|---|
| `steps.tsv` | one row per sample: `yes`/`no` for each step |
| `site.tsv` | the site tables of all samples |
| `consensus_changes.tsv`, `consensus_segments.tsv`, `consensus_markers.tsv`, `consensus_marker_reads.tsv` | the per-sample tables, joined |
| `consensus_by_sample.tsv` | one row per sample and pair: counts by class, on markers, by verdict, markers changed |
| `consensus_by_segment.tsv` | one row per pair and segment |
| `consensus_marker_summary.tsv` | one row per pair and marker: samples where it was read and changed |
