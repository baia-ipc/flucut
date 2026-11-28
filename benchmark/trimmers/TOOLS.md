# The tools compared

Each tool is configured as well as its documentation allows, and tuned
where it has parameters (below); the exact command of every run is
written by `trimmers.py`. Where a tool is not meant for a task, this is
stated instead of running it badly: a comparison is only useful if each
tool is given its best configuration.

## Barbell

Rust; pattern-aware demultiplexing and trimming of Nanopore reads.
Beeloo R, Groot Koerkamp R, Jia X, Broekhuizen-Stins MJ, van IJken L,
Broens EM, Zomer A, Dutilh BE. *Barbell reveals and resolves
demultiplexing and trimming issues in Nanopore data.* Bioinformatics
2026;42(6), https://doi.org/10.1093/bioinformatics/btag349 (PubMed
42233292); https://github.com/rickbeeloo/barbell

The reference to beat. It reports far fewer trimming errors than
`dorado trim` and Flexiplex, and it is fast. Its model is close to the
one needed here: a query FASTA holds the full expected sequences, of
which it takes the shared prefix as the adapter flank and the shared
suffix as the primer flank, the differing middle being the barcode.

For the multisegment RT-PCR this gives, without barcodes, one entry per
end, and with barcoded primers one entry per sample:

    >sample
    <adapter><barcode><primer>

    barbell annotate -q left.fasta,right.fasta -b Ftag,Rtag \
      -i reads.fastq -o anno.tsv -t <threads>
    barbell inspect -i anno.tsv
    barbell filter -i anno.tsv -f filters.txt -o filtered.tsv
    barbell trim -i filtered.tsv -r reads.fastq -o out

(the options of version 0.3.3; the commands as they are run are in
`run-tools.sh`)

with a pattern such as

    Ftag[fw, @left(0..250), >>]__Rtag[<<, rc, @right(0..250)]

Points to check in the comparison, honestly, in both directions:

- Barbell trims the whole matched query, so it removes the conserved
  terminus together with the tail. That is what flucut does by default
  too, so on total primer removal the two should be close; the
  difference to measure is in the **boundary**: how many template bases
  are removed with the primer, and how many primer bases are left.
- A read which begins *inside* a primer (very common at the ends of
  amplicons) has no complete flank. Whether Barbell recovers these, and
  how many template bases it then removes, is one of the main things to
  measure.
- Barbell is a demultiplexer first: with a single sample and no barcode,
  the flank extraction degenerates (prefix and suffix of a single
  sequence). The fair configuration for that case must be found and
  documented, not assumed.
- Its `--use-extended` mode searches for fusion points and other
  artefacts (about 3x slower) and is recommended when consensus quality
  matters, which is exactly our case: it must be included, as well as
  the default mode.
- Barbell has its own simulation and comparison harness
  (`benchmarks/src/simulations`, `benchmarks/src/compare`). Where our
  metrics can be made to match theirs, they are, so that the numbers can
  be compared with the published ones.

## IRMA-core trimmer

The trimmer used today in the CDC MIRA-NF pipeline
(https://github.com/CDCgov/MIRA-NF), with `custom_primers`,
`primer_kmer_len` and `primer_restrict_window`. The closest tool in
purpose: it is meant for exactly this step, before IRMA.

## dorado trim

Oxford Nanopore's basecaller trimming, with `--primer-sequences` for
custom primers (the two forms of Uni12 and the tailed Uni13, each as a
front and a rear primer). dorado is not a conda package: the release
binary is downloaded from Oxford Nanopore. On barcoded reads `dorado
demux` (kit SQK-NBD114-24) runs first. It has no parameter to tune.

## Porechop / Porechop_ABI

Adapter trimming for Nanopore reads, with the primers added as custom
adapters and the built-in adapters off (`-cap`, `-ddb`). Run with its
defaults and tuned (end threshold, extra end trim, splitting of reads at
a primer in their middle).

## cutadapt

General-purpose adapter trimming: Uni12 as a 5' adapter (`-g`), the
reverse complement of the tailed Uni13 as a 3' adapter (`-a`),
`--revcomp -n 2`. cutadapt has no search window, so it is run in two
forms, each tuned (error rate, shortest partial match): not anchored
(the primers found anywhere in a read, which with flanking bases is the
only form that finds them) and anchored (`^`, `$`: the read must begin
and end with the primer, as after the removal of adapters and on
Illumina fragments). The form with `-e 0.2` of the earlier comparison
is kept as a row of its own. cutadapt 5.2 stops on an assertion of
`--revcomp` with the anchored primers at `-e 0.35`, so the grid ends at
0.3.

## BBDuk

k-mer based trimming: two passes, the left end (`ktrim=l
restrictleft=W`) and then the right end (`ktrim=r restrictright=W`),
both strands (`rcomp=t`). Run anchored (`W` 25: the primer must lie at
the read end) and windowed (`W` 40 to 150), each tuned (`k`, `mink`,
`hdist`).

## fastp and fastplong

fastp is meant for Illumina reads: it trims an adapter found at the 3'
end of a read together with every base after it, and cannot remove a
primer at the 5' end. It is given the primers as they are read at the
3' end in either orientation (`--adapter_fasta`), with its quality,
length and poly-G filters off. Given the primers in both orientations
it would cut most reads at their first base. fastplong, the Nanopore
counterpart of fastp, searches both ends and splits reads at an
internal adapter; it is tuned (`--distance_threshold`,
`--trimming_extension`, splitting on or off), with its filters off.

## Alignment-based trimming

`ivar trim` and `samtools ampliconclip` trim by primer position on a
mapped BAM, given a primer BED. They need a mapping step, which the
others do not, and they are the natural comparison for "trim by
position" rather than by sequence. They are run on reads mapped
(`minimap2 -ax map-ont`) to the true genome of the simulation, with the
primer intervals of the conserved termini (the first 12 and the last 13
bases of each segment); `ivar trim -e -q 0 -m 1` (reads without a
primer kept, no quality trimming), `samtools ampliconclip --hard-clip
--both-ends`; the soft-clipped ends are removed in both. A real sample
never has its true genome: their results are upper bounds. Their
primer intervals lie at the segment ends only, so neither removes the
primer of an internally primed read.

## The tuning

Every tool with parameters is tuned on reads of its own: the parameter
sets of its grid (`trimmers.py grid <tool>`) trim reads simulated with
a seed which the comparison does not use, and the set with the fewest
misplaced bases (template removed or lost, primer, flank and
internal-site bases kept) is chosen for each kind of reads. A grid
reaches past the value chosen on each side where the tool allows it.
flucut is not tuned: it runs with its defaults.

## IRMA itself

IRMA has no primer trimming: it has a single `ADAPTER` sequence, matched
exactly or with one mismatch. It is therefore not a tool in the
comparison, but the consumer of the output: the effect of each tool on
the IRMA consensus, at the segment ends, is one of the measures.
