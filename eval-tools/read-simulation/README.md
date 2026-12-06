# read-simulation

Simulates amplicon reads of the influenza multisegment RT-PCR with the
origin of every base known, and scores the result of a tool against that
truth: the trimmed reads, the consensus of an IRMA run, the read ends
flucut classified. It needs no dataset of ours: the genome is yours
(`make-genome.sh` builds one, `find-genomes` and `make-genome-set` fetch
others).

## Install

    mamba env create -f environment.yml
    conda activate read-simulation

## Quick start

    read-simulation simulate genome.fasta work/sim --reads-per-segment 400
    flucut -o work/flucut work/sim/reads.fastq.gz
    read-simulation score-reads work/sim work/flucut/reads.fastq.gz flucut

`work/sim` holds `reads.fastq.gz`, `truth.tsv.gz` (the origin of every
base and the category of each read), `ends.tsv.gz` (the origin, site and
primer of each read end) and `sites.tsv` (the internal priming sites
found in every segment). The last command prints the reads written and
lost, the template bases removed and the primer bases kept.

Primers also anneal inside the segments. To simulate it at both ends,
with the right primer untailed or tailed, and to score the end origins
and categories flucut gives (run flucut with `--chimeras keep`):

    read-simulation simulate genome.fasta work/sim2 --reads-per-segment 2000 \
        --internal-share 0 --internal-5p-share 0.04 --internal-3p-share 0.04 \
        --right-tails none:0.5,CGGGTTATT:0.5
    flucut --chimeras keep -o work/flucut2 work/sim2/reads.fastq.gz
    read-simulation score-end-calls work/sim2 work/flucut2/reads.fastq.gz

## Commands

| command | what it does |
|---|---|
| `simulate` | amplicons of a genome as reads: sequencing errors, flanks, barcodes, joined amplicons, internal priming at both ends, tails of the right primer |
| `mix` | joins simulations into samples of two strains |
| `score-reads` | what a trimmer kept and removed, against the truth |
| `score-consensus` | an IRMA consensus against the true genome: missing and extra ends, substitutions, indels, the codon of the internal priming site |
| `score-read-ends` | the origin and position of the read ends flucut reports (module `read_simulation.score_read_ends`) |
| `score-end-calls` | the end origins and read categories flucut gives, against the truth: precision, recall, confusion tables |
| `make-genome-set`, `find-genomes`, `genome-from-run` | choose or build the genomes to simulate from |

`read-simulation <command> -h` shows the usage of each. More in
[docs/genome.md](docs/genome.md) (the genome and how reads are simulated)
and [docs/scoring.md](docs/scoring.md) (what each scorer counts).

`score-consensus` compares one consensus with the true genome. Comparing
the consensus of two runs with each other is
[irma-before-after](../irma-before-after/README.md).

## Tests

    python -m pytest tests
