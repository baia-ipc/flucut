# amplicon-classifier

Classifies the reads of an influenza A amplicon sample from their
mapping. **Influenza A only**: it searches the two conserved termini of
influenza A and numbers the segments as influenza A does.

flucut is fast because it does not map the reads: it classifies each read
end from a probe of 32 bases after the primer. `amplicon-classifier`
takes the time flucut does not: it maps every read base by base to
complete segment references and classifies, from the alignment, each
amplicon end (the primer at it; terminal, internal, or undetermined
where the mapping cannot place it) and each amplicon, in flucut's own
categories (`terminal_5p`, `internal_5p`,
`internal_3p`, `deletion`, `fragment`, `unplaced_amplicon`,
`unplaced_fragment`), so that the two compare name by name. It shares
with flucut only the definitions of these classes; it detects them by
its own simple means, from the alignment, and calls `undetermined` the
ends and amplicons it cannot classify so (see
[How it works](docs/method.md)). It also measures the internal priming sites, the amplicon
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

This provides minimap2, samtools and the Python packages (edlib, numpy,
biopython, docopt, loguru, pytest). The environment of
irma-before-after runs all three packages.

## Quick start

The reads of one sample, as they were before flucut. First choose the
reference of each segment from flucut's built-in set (run flucut once so
that it downloads the set), then classify against them:

    ./choose-references -j 16 -o refs/sample1.fasta sample1.fastq.gz
    ./amplicon-classifier -j 16 -r refs/sample1.fasta \
        -o classifier/sample1 sample1.fastq.gz

Open `classifier/sample1/classifier_report.html`. A sample of a million
reads takes about two minutes with 32 threads.

To classify the same reads again later without mapping them again, keep
the alignments:

    ./amplicon-classifier -j 16 -r refs/sample1.fasta \
        --alignments alignments/sample1 -o classifier/sample1 \
        sample1.fastq.gz

The first run maps the reads and keeps the alignments in
`alignments/sample1/`; the next runs read them, and give the same
per-read table a mapping would. `--only-align` makes the alignments
alone.

## Inputs

| input | option | used for |
|---|---|---|
| reads (FASTQ, gzipped or not) | argument | everything: the reads before flucut are best, their primers are the evidence |
| segment references | `-r` | one complete record per segment, e.g. written by `choose-references`; any complete segment references can be given |
| kept alignments | `--alignments` | a directory: read if they are those a mapping would make, else made there |
| sample name | `-n` | default: the name of the first reads file |

The reads written by flucut can be given instead: coverage, positions
and deletions are measured all the same, but the primers are gone, so
the origin of the ends cannot be told from them.

Settings: `--min-deletion` (the smallest internal deletion, 80 bases, as flucut),
`--irma-config` (the `logs/run_info.txt` of the IRMA run that assembles
the reads, or the parameter file of its module, e.g. `FLU-minion.sh`; the
minimum read length `MIN_LEN` is read from it, 150 for `FLU-minion`, and
differs by platform) or `--min-part-length` (the same, given as a number).
A read with internal deletions, cut at them, gives parts, and IRMA
discards those shorter than its minimum length, so their bases no longer
count as depth. They are counted in the summary (`short_parts`) and in
the column `cut_class` of the table: `cut_short_end` (a short part at an
end of the template) and `cut_short_between` (one between two
deletions). Without a minimum length no part is counted,
`--min-junction-reads` (the smallest cluster of reads with the same
deletion that the summary lists, 20),
`--max-site-mismatches` (an internal priming site whose template differs
from the primer at more bases is not listed, 5; `all` lists every
site).

## Outputs

In the output directory:

| file | content |
|---|---|
| `reads.tsv.gz` | one line per amplicon of each read: its ends, primers, origins, class, deletions, the template in the read and the layout of the read |
| `classifier_summary.json` | every count and measure of the report |
| `references.fasta` | the references the reads were classified against (those given with `-r`) |
| `classifier_report.html` | the report (self-contained) |
| `offtarget_amplicons.fasta` | a typical read of each group of amplicons which are not influenza |

The first three are the contract with the other packages; their columns
and members are described in [the output reference](docs/output.md).

## Choosing the references: `choose-references`

From a set of complete segment references of several subtypes (default:
flucut's current built-in set, as flucut caches it), `choose-references`
takes for each segment the record to which a sample of 20,000 reads
maps best, and writes them with a record of the choice beside them
(`refs/sample1.json`: the set, the reads, the evidence, the subtype each
candidate names). With `--adapt` the chosen records are given the bases
of the sample (positions unchanged); without it they are the public
records as they are. Use `--adapt` when the sample may be far from every
record of the set: for example, on two of three simulated samples it raised
the share of internal primer ends found from 0.79 and 0.85 to 0.97 and
0.92, for about 100 s more per sample. amplicon-classifier reads the
record with the references, for the subtype of the sample in its
summary.

## Kept alignments

The directory of `--alignments` holds `alignments.bam` (minimap2's
records in its own order, those of each read together), the
`references.fasta` they were mapped to and `alignments.json` (minimap2's
version and options, the reads by path, size and a hash of their first
and last megabyte, the references by MD5). They are used only while all
of these are unchanged; otherwise the reads are mapped again. Files are
written under a temporary name and renamed when complete, and the
record last, so several machines can share the directory. BAM needs
samtools; without it they are kept as `alignments.sam.gz`. For example, nanopore reads take about 0.9 GB of
BAM per million reads.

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
