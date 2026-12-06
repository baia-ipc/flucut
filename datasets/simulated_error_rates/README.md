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

`samples.tsv`: `sample`, `error_rate`, `joined_share`, `reads_1`, `truth`.
Both paths are read from the root of the data tree: `reads_1` is
`datasets/simulated_error_rates/readsets/<sample>/reads.fastq.gz`, `truth`
the directory `datasets/simulated_error_rates/readsets/<sample>` (with
`truth.tsv.gz`, `genome.fasta`, `site.tsv`).

## Where it comes from

The genome (`references/simulated_error_rates/genomes/genome.fasta`,
downloaded from NCBI on 2026-11-27 by `eval-tools/read-simulation/make-genome.sh`) is the
internal genes of A/Puerto Rico/8/1934 (H1N1) with the HA of
A/chicken/Cambodia/X0815302/2013 (H5N1), which carries the Uni12-like
internal priming site; `eval-tools/read-simulation/docs/genome.md` says why. It is the genome of `simulated_primer_schemes` too.

The reads were simulated on 2026-11-27 for the trimmer benchmark
(`code/datasets/simulated_error_rates/`) with
`read-simulation simulate` and its default seed (1):

    read-simulation simulate genome.fasta \
        readsets/error_<rate> --error-rate <rate>
    read-simulation simulate genome.fasta \
        readsets/joined_error_0.04 --error-rate 0.04 --joined-share 0.05

`make_dataset.sh [<data root>]` makes the dataset (genome, reads and
`samples.tsv`) in the data tree. Run on 2026-11-29 with the scripts of
commit `25806d28`, given the genome above, it gave the same reads, truth
and sites, base for base, and the same `samples.tsv` (the download of
the genome was not repeated).
