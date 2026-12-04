# amplicon-classifier

Classifies the reads of an influenza A amplicon sample from their
mapping. **Influenza A only**: it searches the two conserved termini of
influenza A and numbers the segments as influenza A does.

flucut is fast because it does not map the reads: it classifies each read
end from a probe of 32 bases after the primer. `amplicon-classifier`
takes the time flucut does not: it maps every read base by base to
complete segment references and classifies, from the alignment, each
amplicon end (the primer at it; terminal, internal or not located) and
each amplicon, in flucut's own categories (`full`, `internal_5p`,
`internal_3p`, `deletion`, `fragment`, `unplaced_amplicon`,
`unplaced_fragment`) and by flucut's rules, so that the two compare
name by name; and it measures the internal priming sites, the amplicon
lengths and the coverage by read origin.

Its per-read table and summary are the evidence the comparison packages
read, so that they never map the reads again:
[predictions-eval](../predictions-eval/README.md) compares flucut's
predictions with it, [irma-before-after](../irma-before-after/README.md)
compares IRMA runs by it. See [eval-tools](../README.md) for how they fit
together.

## Install

    mamba env create -f environment.yml
    conda activate amplicon-classifier

This provides minimap2 and the Python packages (edlib, numpy, docopt,
loguru, pytest). The environment of irma-before-after runs all three
packages.

## Quick start

The reads of one sample, as they were before flucut:

    ./amplicon-classifier -j 16 -o classifier/sample1 sample1.fastq.gz

Open `classifier/sample1/classifier_report.html`. A sample of a million
reads takes about two minutes with 32 threads.

## Inputs

| input | option | used for |
|---|---|---|
| reads (FASTQ, gzipped or not) | argument | everything: the reads before flucut are best, their primers are the evidence |
| segment references | `-r` | default: the set flucut downloads (`~/.cache/flucut`) |
| sample name | `-n` | default: the name of the first reads file |

The reads written by flucut can be given instead: coverage, positions
and deletions are measured all the same, but the primers are gone, so
the origin of the ends cannot be told from them.

Settings: `--error-rate` (errors in a primer, as a share of its length),
`--terminal-window` (an end whose template begins at most this many
bases from the conserved terminus is terminal), `--min-edge-bases` (a
primer overhanging the edge of a read with fewer bases inside it is
kept only at a terminal end); their defaults
are flucut's, set in `amplicon_classifier/flucut_rules.py`.
`--min-deletion` (the smallest internal deletion, 80 bases, as flucut),
`--max-site-mismatches` (an internal priming site whose template differs
from the primer at more bases is not listed, 5; `all` lists every
site).

## Outputs

In the output directory:

| file | content |
|---|---|
| `reads.tsv.gz` | one line per amplicon of each read: its ends, primers, origins, class, deletions, the template in the read and the layout of the read |
| `classifier_summary.json` | every count and measure of the report |
| `references.fasta` | the reference of each segment, chosen and adapted to the sample |
| `classifier_report.html` | the report (self-contained) |
| `offtarget_amplicons.fasta` | a typical read of each group of amplicons which are not influenza |

The first three are the contract with the other packages; their columns
and members are described in [the output reference](docs/output.md).

## The codon at a site: `site-codon`

A second command counts the codon at one site (for example the internal
priming site of HA) in any reads, by where the reads come from. The
reads are mapped to the reference with the codon masked (NNN), so that
the aligner favours neither the template codon nor the primer's; a read
whose amplicon begins at the site, on either strand, is `primed`, and a
read that came through the site from upstream is `spanning` and carries
the template:

    site-codon -r ha.fasta --codon 1080 --site 1076 --preset map-ont \
        --sample s1 reads.fastq.gz

With `--primer AGCRAAAGCAGG` (the primer as it anneals at the site) a read
that begins at the site is `primed` only if it carries the primer's bases
where the primer and the reference differ outside the codon; one that
carries the reference's is a `fragment_start` (a piece of template that
happens to begin there: common on fragmented libraries), and two more
classes keep what cannot be told apart out of both: `primed_unreached`
(the read does not reach such a base) and `primed_mixed`. Without
`--primer`, position alone makes a read primed.

The positions are 0-based. The output (TSV: sample, read set, class,
codon, strand, reads) counts each class by the bases at the codon, by
strand (the two strands should give the same shares), and ends with
`background` rows: the reads mapped, the alignment starts in the window
of the site and the median of the windows tiled over the reference, to
say whether starts at the site are more frequent than elsewhere. Run
`site-codon -h` for the options.

## Documentation

- [Tutorial](docs/tutorial.md): one sample, a whole run, your own
  references.
- [Outputs and report](docs/output.md): each part of the report, every
  column of the per-read table, the summary.
- [How it works](docs/method.md): the method, how it was checked, its
  limits.

## Tests

    python -m pytest tests

They include the whole classification of simulated reads with a known
truth (`read-simulation simulate` of flucut; skipped without
minimap2).
