# Simulated reads of each primer scheme

Reads of one influenza A genome (`genome.fasta` in each directory: the
genome of `references/simulated_primer_schemes/`), simulated as the
amplicons of each primer scheme of flucut, 3,200 reads per scheme, with
the origin of every base known (`truth.tsv.gz`):

    python3 -I benchmark/simulation/simulate.py genome.fasta <dir> \
        --scheme-a <scheme> --shuffle

(simulate.py of flucut commit 5c52a1d5, default seed and error rate.)

| sample | scheme | primers |
|---|---|---|
| `uni12-mbt13` | `uni12-mbt13` | Uni12 and the MBT-tailed Uni13 (flucut's default scheme of influenza A) |
| `mbt` | `mbt` | the primers of the MBTuni protocol, tailed |
| `opti` | `opti` | the primers of the Opti protocol, tailed |
| `uni-inf` | `uni-inf` | the primers of the universal (Uni/Inf) protocol, tailed |
| `uni` | `uni` | Uni12 and Uni13 without tails |

`samples.tsv`: `sample`, `protocol` (the scheme simulated), `primer_scheme`
(the scheme flucut should choose; `untailed` for primers without tails),
`reads_1`, `truth` (both read from the root of the data tree; `truth`
is the directory of the simulation, `datasets/simulated_primer_schemes/readsets/<sample>`).
