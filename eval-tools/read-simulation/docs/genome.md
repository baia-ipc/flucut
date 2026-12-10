# Simulated reads and their genomes

Most measures of the benchmark use simulated reads, so that the truth
is known for every base. The scripts:

| command | what it does |
|---|---|
| `simulate` | amplicon reads of a genome, with the origin of every base (`truth.tsv.gz`) and of every read end (`ends.tsv.gz`) |
| `mix` | joins simulations, for samples of two strains |
| `make-genome-set <table.tsv> <outdir>` | downloads the genomes of a table of accessions, and refuses a genome whose segments lack a conserved terminus |
| `find-genomes <subtype> <first year> <last year> <references>` | the recent isolates of a subtype whose eight GenBank records all carry both termini |
| `genome-from-run` (`genome-from-run.sh`) | a genome read from a sequencing run: its reads trimmed and assembled by IRMA with the elongation, the conserved termini added, for viruses whose GenBank records lack the termini |
| `make-genome.sh <outdir>` | downloads the constructed genome described below |

Each command is run as `read-simulation <command>`; `-h` or no arguments shows its usage.

## The genome

`make-genome.sh` downloads it from NCBI:

- segments 1-3 and 5-8: A/Puerto Rico/8/1934 (H1N1), RefSeq
  NC_002016.1 to NC_002023.1 (except NC_002017.1, its HA): complete,
  with both conserved termini;
- segment 4: the HA of A/chicken/Cambodia/X0815302/2013 (H5N1),
  KF918483.1, complete with both termini.

The combination (PR8 internal genes with an H5 HA) is constructed for
the simulation; it is not a sequenced isolate.

Why this HA: in the Cambodian H5N1 HA sequences of GenBank,
the bases after the motif GLFGAIAG read `AGCTATAGCAGG`, which differs
from the Uni12 primer `AGCRAAAGCAGG` at two positions: the R is on the
third base of an Ala codon (silent), and the T of the Ile codon `ATA`
becomes the A of `AAA` (Lys). This is the I351K artefact of
`docs/manual/internal_priming.rst` of the repository, found in the public sequences (residue 6 of
HA2, at the start of the fusion peptide; 351 is counted on the HA0
precursor from the initiator methionine). In
KF918483.1 it is the only position with as few mismatches (2), at
1078-1089 (1-based).

## The reads

`simulate` simulates amplicons of the default scheme of flucut for
the type of the genome (`--virus`): for influenza A the degenerate
untailed Uni12 primer and the tailed Uni13 primer, the same in every
segment; for influenza B the pair of the IBV-GA2 cocktail designed for
each segment. 400 reads per segment by default. Each read gets an
orientation, random flanking bases (0-40 at each end, standing for
adapter and barcode remnants: random, not a real adapter;
`--flank-max 0` gives reads without them, which begin with the primer
as after the removal of the adapters), sometimes a
start or an end inside a primer (10% each) or a break in the middle
(5%), and substitutions, insertions and deletions at a rate drawn for
each read (mean 4%). 1% of the full amplicons are primer dimers. The R
of Uni12 is A or G at random in each read. All of these are modelling
choices, not measured properties of a run. The origin of each base of
each read is written to `truth.tsv.gz`.

With `--wrong-pair-share` (influenza B), a share of the amplicons began
at the terminus of their segment but were primed by the pair of other
segments: their primer bases are not the sequence of that segment, and
flucut has to remove all of them. `studies/trimming_comparison` with
its settings `influenza_b.yaml` measures that.

With `--joined-share`, a share of the reads is two amplicons joined end
to end (the second one of any segment, each in its own orientation,
0-20 other bases between them): a tool which splits reads is scored on
them, by the reads split wrongly and those not split
(`read-simulation score-reads`). The default has none.

## Internal priming

A primer anneals where its 3' end matches the template: the last 6
bases with at most 1 mismatch, the last 2 with none, the whole primer
with at most 5 (`--max-site-mismatches`), at least 15 bases from the
terminus (`--min-site-distance`). `simulate` looks for such sites in
every segment, for the left primer (Uni12 in influenza A; a 5' site) and
for the right primer (Uni13; a 3' site), and lists them in `sites.tsv`.
A read primed at a site starts (5') or ends (3') with the bases of the
primer, which replace those of the template. A site is drawn with
weight 2^-mismatches.

    read-simulation simulate genome.fasta work/sim --internal-share 0 \
        --internal-5p-share 0.04 --internal-3p-share 0.04

- `--internal-5p-share`, `--internal-3p-share`: the share of all reads
  with a 5' and a 3' site. The site is drawn among those of every
  segment, so a segment has internal reads in proportion to its sites,
  and they count in its reads. A read with both is primed at both in one
  segment, the 3' site after the 5' site.
- `--internal-share`: that share of the HA reads starts at the position
  of HA most similar to the left primer (written to `site.tsv`); it
  reproduces a known artefact of the public HA sequences.
- `--right-tails`: the tail of the right primer of each amplicon, drawn
  from `<tail>:<weight>,...`, where a tail is a sequence, `none` or
  `scheme` (the tail of the primer scheme): `none:0.5,CGGGTTATT:0.5` is
  half untailed, half with the tail CGGGTTATT. Without the option, every
  amplicon has the tail of the scheme.
- `--broken-share`: the share of amplicons broken in the middle.

## The truth tables

`truth.tsv.gz` has a line for each read: `read`, `segment`, `kind`,
`strand`, `labels` (the origin of each base), `barcode`, `amplicons` and
`category`, the category flucut should give the read: `terminal_5p`,
`internal_5p`, `internal_3p`, `fragment` or `unplaced_fragment` (a
primer dimer).

`ends.tsv.gz` has two lines for each read, one for each end of the
amplicon (`5p`, the Uni12 end, and `3p`, the Uni13 end), whatever the
strand of the read:

| column | meaning |
|---|---|
| `origin` | `terminal`, `internal`, or `no primer` (fewer than 6 primer bases left in the read) |
| `site` | 0-based start on the plus strand of the template bases the primer replaces (`.` without a primer) |
| `position` | the first base of the segment after a 5' primer, the last before a 3' primer (1-based): where the end should be placed |
| `distance` | bases between the site and the terminus (0 if terminal) |
| `mismatches` | primer against template at an internal site |
| `tail` | the tail of the primer (`none` if untailed) |
| `kept` | primer bases, not those of the tail, left in the read |

The category follows the ends: a dimer is `unplaced_fragment`; an
internal 5' end gives `internal_5p`; else an internal 3' end gives
`internal_3p`; else a terminal 5' end gives `terminal_5p`; else `fragment`.
