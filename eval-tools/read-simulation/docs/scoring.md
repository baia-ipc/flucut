# Scoring against the truth

The scorers read the simulation directory written by `read-simulation simulate`
(its truth gives the origin of every base and every read end) and the output of a tool.

## The reads of a tool: `score-reads`

    read-simulation score-reads work/sim \
        work/flucut/reads.fastq.gz flucut

It finds each written read in its input read and counts the reads
written and lost (and the template bases of the reads lost), the
template bases removed from the reads written, the primer bases kept
(in all, and apart those of the primer tails and those of the
conserved termini, which flucut keeps on purpose at the terminal ends
when it has references), the flanking bases kept, the primer bases
kept at the internal priming site, and the reads split: flucut writes a
read which holds several amplicons as several reads, so it can write
more reads than it was given.

## The consensus of IRMA: `score-consensus`

    read-simulation score-consensus work/sim \
        work/irma/flucut flucut

It aligns the consensus of each segment of an IRMA run (the amended
consensus, or with `--plain` the majority consensus) to the true
segment, and counts the bases missing and those beyond each end, the
differences inside, the ambiguous bases and the Ns. It also reads the
codon of the internal priming site (`site_codon`: bases 5 to 7 of the
site, ATA in the template, AAA in the primer), whatever the genome.

## The read ends flucut classified: `score-read-ends`

    read-simulation score-read-ends work/sim work/flucut/reads.fastq.gz \
        references.fasta

For each simulated read end with a primer it checks that flucut found it,
that the origin it reports (terminal or internal) is right and that its
position on the reference is within 5 bases of the true one (the true
position is carried to the reference by a global alignment of the
simulated segment with it), at both ends and at internal sites of
every segment. Run flucut with `--chimeras keep`. One line per segment. As a
module: `read_simulation.score_read_ends.score()`.

## The end origins and categories flucut gave: `score-end-calls`

    read-simulation score-end-calls work/sim work/flucut/reads.fastq.gz \
        [work/scores]

For each read it compares the origin flucut gives each end (`ol`, `or`
tags: terminal, internal; no primer if it found none) and the category of
the read (`ct`) with the truth of `ends.tsv.gz` and `truth.tsv.gz`.
Primer dimers and joined reads are left out; a read flucut did not
write is `not written`, one it wrote as several is `split` (run flucut
with `--chimeras keep`). It prints, for the internal origin of each end and
for each category, the reads which agree, those flucut gave it, those
with it in the truth, the precision and the recall. With an output
directory it writes `confusion.tsv` (truth against flucut, per end and
for the category) and `per_read.tsv` (truth and calls of each read with
the site, distance from the terminus, mismatches, tail and primer bases
kept, to find what the misses have in common).

