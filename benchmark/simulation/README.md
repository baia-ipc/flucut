# Simulated reads

Most measures of the benchmark use simulated reads, so that the truth
is known for every base. The scripts:

| script | what it does |
|---|---|
| `make-genome.sh <outdir>` | downloads the constructed genome far from the built-in references ("The genome" below) |
| `genome-from-run.sh <reads> <name> <outdir> <IRMA>` | a genome read from a sequencing run: its reads trimmed and assembled by IRMA with the elongation, the conserved termini added (`genome_from_run.py`), for viruses whose GenBank records lack the termini |
| `find_complete_genomes.py <subtype> <first year> <last year> <references>` | the recent isolates of a subtype whose eight GenBank records all carry both termini |
| `fetch_genomes.py [--virus b] <table.tsv> <outdir>` | downloads the genomes of a table of accessions, and refuses a genome whose segments lack a conserved terminus |
| `simulate.py <genome.fasta> <outdir> [options]` | amplicon reads of a genome, with the origin of every base (`truth.tsv.gz`) |
| `mix_reads.py <outdir> <seed> <simulation dir>...` | joins simulations, for samples of two strains |

Each script gives its usage in its first lines.

## The genome

`make-genome.sh` downloads it from NCBI:

- segments 1-3 and 5-8: A/Puerto Rico/8/1934 (H1N1), RefSeq
  NC_002016.1 to NC_002023.1 (except NC_002017.1, its HA): complete,
  with both conserved termini;
- segment 4: the HA of A/chicken/Cambodia/X0815302/2013 (H5N1),
  KF918483.1, complete with both termini.

The combination (PR8 internal genes with an H5 HA) is constructed for
the simulation; it is not a sequenced isolate.

Why this HA: in the Cambodian H5N1 HA sequences of GenBank (30 checked),
the bases after the motif GLFGAIAG read `AGCTATAGCAGG`, which differs
from the Uni12 primer `AGCRAAAGCAGG` at two positions: the R is on the
third base of an Ala codon (silent), and the T of the Ile codon `ATA`
becomes the A of `AAA` (Lys). This is the I351K artefact of
`docs/internal-priming.md` of the repository, found in the public sequences (residue 6 of
HA2, at the start of the fusion peptide; 351 is counted on the HA0
precursor from the initiator methionine). In
KF918483.1 it is the only position with as few mismatches (2), at
1078-1089 (1-based).

## The reads

`simulate.py` simulates amplicons of the default scheme of flucut for
the type of the genome (`--virus`): for influenza A the degenerate
untailed Uni12 primer and the tailed Uni13 primer, the same in every
segment; for influenza B the pair of the IBV-GA2 cocktail designed for
each segment. 400 reads per segment by default. A share of the HA reads (default 0.6) starts at
the internal site with the bases of the primer. Each read gets an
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
(`../scoring/score_reads.py`). The default has none.
