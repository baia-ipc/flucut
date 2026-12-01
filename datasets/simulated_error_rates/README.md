# Simulated reads at several error rates

Nanopore-like reads of one influenza A genome, simulated as amplicons of
flucut's default scheme of influenza A (`uni12-mbt13`), 400 reads per
segment (3,200 per sample), with the origin of every base known
(`truth.tsv.gz`). The samples differ in the mean error rate of the reads,
and one holds reads of two amplicons joined end to end, as a ligation
library gives: it is the set on which a trimmer that splits reads must
still split them.

| sample | mean error rate | joined amplicons |
|---|---|---|
| `error_0.01` | 1% | none |
| `error_0.02` | 2% | none |
| `error_0.04` | 4% | none |
| `error_0.08` | 8% | none |
| `error_0.12` | 12% | none |
| `joined_error_0.04` | 4% | 5% of the reads (`--joined-share 0.05`) |

`samples.tsv`: `sample`, `error_rate`, `joined_share`, `reads_1`, `truth`
(the directory of the simulation: `reads.fastq.gz`, `truth.tsv.gz`,
`genome.fasta`, `site.tsv`).

## Where it comes from

The genome (`genome/genome.fasta`, downloaded from NCBI on 2026-11-27 by
`benchmark/simulation/make-genome.sh` of the flucut repository) is the
internal genes of A/Puerto Rico/8/1934 (H1N1) with the HA of
A/chicken/Cambodia/X0815302/2013 (H5N1), which carries the Uni12-like
internal priming site; `benchmark/simulation/README.md` of the repository
says why. It is the genome of `simulated_primer_schemes` too.

The reads were simulated on 2026-11-27 for the trimmer benchmark
(`code/datasets/simulated_error_rates/`) with
`benchmark/simulation/simulate.py` and its default seed (1):

    python3 -I benchmark/simulation/simulate.py genome/genome.fasta \
        reads/error_<rate> --error-rate <rate>
    python3 -I benchmark/simulation/simulate.py genome/genome.fasta \
        reads/joined_error_0.04 --error-rate 0.04 --joined-share 0.05

`make_dataset.sh <flucut repository> [<output dir>]` makes the dataset
(genome, reads and `samples.tsv`). Run on 2026-11-29 with the scripts of
commit `25806d28`, given the genome above, it gave the same reads, truth
and sites, base for base, and the same `samples.tsv` (the download of
the genome was not repeated).
