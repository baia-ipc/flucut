<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)"
            srcset="docs/logo/flucut-banner-dark-640.png">
    <img alt="flucut" src="docs/logo/flucut-banner-640.png" width="480">
  </picture>
</p>

# flucut

flucut is a comprehensive QA/QC-tool for influenza whole-genome sequencing. 
It targeted to Nanopore Flu A sequencings but compatible with Illumina and Flu B, whereas some functionalities
are not available in them (e.g. marker search in Flu B).

In about 1 minute (for a typical Nanopore run), flucut will:
- classify the amplicons, including:
  - those from the entire template, which are the intended ones
  - those originating from inexact internal priming, which can cause wrong base calls in
    assembly programs such as IRMA
  - those containing internal deletions, e.g. originating from DIPs, which in some case
    cause misassemblies over the junction
  - those from fragmented amplicons
  - reads containing the concatenation of multiple amplicons
- remove adapters and other library-derived spurious sequences beyond the primers
- remove the primer-derived bases in internal priming segments 
- split reads containing multiple amplicons joined end-to-end
- estimate the coverage plots for each segment accurately before any read mapping is done
- classify the subtype of influenza A
- report reads of a second HA or NA subtype in a sample (a mixed infection, a contamination
  or barcode crosstalk: the reads do not say which)
- analyze presence of patterns typical of low/high pathogenicity
- read the amino-acid markers of host adaptation, receptor binding and antiviral
  resistance (PB2 627 and 701, PA 38, NA 275, HA 226/228, M2 31, the NA stalk,
  the NS1 C-terminus and PB1-F2) straight from the reads, with the share of the
  reads carrying each residue, so that a minority a consensus would hide is seen

The classification of the amplicon type, subtype and markers requires reference sequences.
These can be (1) a built-in set, which is downloaded from NCBI on first use (2) the seed
sequences used by IRMA (3) a user-provided reference dataset.

## Building

Only a C compiler and `make` are needed
(the source code of all libraries used, i.e. libcbaia,
edlib, libyaml, zlib, libdeflate is included in the `ext` directory).

To compile just run:
```
make
```

The compiled executable is then ``bin/flucut`` and does not require any other file,
thus it can be moved or linked to any other directory the user desires (e.g. one specified
in the PATH environmental variable).

## Usage

For the basic usage, just specify the output directory and the input file (fastq, fastq.gz, ubam) or
directory (for Nanopore one barcode directory or a fastq-pass directory with multiple barcode subdirectories), here
some examples

```
flucut -o trimmed sample1.fastq.gz  # a single file
flucut -o outdir barcode02/         # a single barcode
flucut -o allout myrun/fastq_pass/  # a run directory containing barcode subdirectories
```

To make it faster, you can use multiple threads, which can be set with the ``-j`` option (default is 4 threads).

The output is as fastq.gz will be `<outdir>/<filename_or_barcode>.fastq.gz`, one file per sample, ready for IRMA.
While flucut runs, or when it has finished open the dashboard in a browser:
it is located in `<outdir>/flucut_dashboard.html` (a printable version of the same is called "report" and
is under `outdir/flucut_report.html`). A machine-readable version is `flucut_summary.json`.

Flucut will determine most parameters by itself, while reading the first reads: the primer scheme,
the virus (Flu A or B), the sequencing platform (Nanopore or Illumina),
the error rate (estimated from errors in the known primer sequences). These automatic settings can be overridden (see below).

### Choosing the reference set

There are two common ways of using flucut: on a built-in set of sequences
(nothing to do, it will download the sequences from Genbank automatically on first usage and cache them), or using the IRMA seed sequences as reference
(but the UTRs are still from the Genbank sequences, since the IRMA seed sequences lack them).

To use the IRMA sequences, you need to know where IRMA is installed (e.g. `/opt/flu-amd/`) and then use a script included in the scripts directory as follows:
```
python3 scripts/irma_references.py --irma /opt/flu-amd/IRMA_RES --save-config
```
The path to the set is stored in the configuration file `~/.config/flucut/config`, that can be edited if you want to switch back to the built-in set.

Two more uncommon options are: use a own file (specified with `-r <references.fasta>`) or turn off the references (`-r off`,
which is not reccomended since it will also turn off most of its functionality and transform it mostly in an indiscriminate primer cutter).


### Overriding the automated parameter choice

The automated parameter choice work very well on all our tests, but if you want you can override them, using the following options:

- `--virus a|b|both` says which types a run may hold. The default is `both`,
   which incurs in a small performance loss, of a fraction of a second per run.

- `-p`: the platform: `nanopore` (reads of whole amplicons), `illumina`
  (reads of fragments of the amplicons: the primer is at the read start;
  window 10, minimum length 1, no adapter search) or `auto` (default:
  Illumina if the first reads are of a fixed length of at most 320
  bases, nanopore otherwise). A platform given is checked against the
  first reads: flucut stops if they are clearly of the other platform
  (`--no-platform-check` runs it anyway) and warns if they may be;

- `-s <scheme>`: the primer scheme, i.e. the primers searched at the read
  ends (see "Supported primers" below). The default, `auto`, chooses the
  scheme of influenza A from the primer tails found in the first reads; where
  they do not single one out, the scheme of `--virus` is used: `uni12-mbt13`
  for `a`, `ibv-ga2` for `b` and `uni12-mbt13+ibv-ga2` for `both`.

- `-e`: errors allowed in a primer: a percentage of its length (`-e 20%`,
  or as a fraction, `-e 0.2`), a number of bases (`-e 3`), or `auto`,
  the default: 20%, or 30% if the primers of the first 1000 reads have
  at least 4% errors;

## flucut and IRMA

Our idea of workflow is: flucut trims the primers; IRMA assembles the segments.

IRMA does not trim the universal primers (it matches a single adapter, exactly or with one
mismatch), so without flucut the primer-derived bases, including those of
the internally primed reads, are written into the consensus as false
variants (e.g. the HA artefact at the Uni12-like site). Run flucut first,
then IRMA on the trimmed reads, one sample at a time.

Here an example with Nanopore sequences using the `FLU-minion` module of IRMA:

```
flucut -o trimmed /data/run1/fastq_pass
for fq in trimmed/*.fastq.gz; do
  sample=$(basename "$fq" .fastq.gz)
  IRMA FLU-minion "$fq" "irma/$sample"
done
```

`flucut` writes one trimmed `trimmed/<barcode>.fastq.gz` per sample (plus
the tables and the report); IRMA reads one of them at a time and writes
the per-segment consensus to `irma/<barcode>/` (`A_HA_*.fasta`,
`A_NA_*.fasta`, ...).

For Illumina, trim with `flucut` and assemble with the paired `FLU` module of IRMA instead
of `FLU-minion`.

## flucut during the sequencing (Nanopore live mode)

flucut can be used while the Nanopore machine is still runnnig.
For this use the ``--live`` mode and open the HTML dashboard to monitor its results.

You can also set these parameters to control the live mode (or leave them to the default):
- `--min-age`: time after which a sequencing file is considered final
(completely written) and thus processed by flucut (default: 60 s)
- `--timeout`: time without new files appearing after which flucut
live automatically stops (in completed runs, once the `final_summary_*.txt`
file written by MinKNOW appears, flucut is stopped)
- `--resume`: resume an interrupted live run, where it stopped

## Output by category

- with `--by-category`, seven files per sample are written instead of
  `<name>.fastq.gz`, one for each category of reads
- here is the list of files:
  | file | reads |
  |---|---|
  | `<name>.terminal_5p.fastq.gz` | 5' terminal reads: the amplicon started at a segment end, and its 3' end was not internally primed; the read may end before its 3' end |
  | `<name>.internal_5p.fastq.gz` | internally primed at the 5' end: the amplicon started inside the segment |
  | `<name>.internal_3p.fastq.gz` | internally primed at the 3' end only: a primer annealed inside the segment at the far end of the amplicon |
  | `<name>.deletion.fastq.gz` | internal deletions: the two ends of a segment joined |
  | `<name>.fragment.fastq.gz` | fragments: placed on a segment, but no primer at the 5' end (broken molecules, truncated reads), however long |
  | `<name>.unplaced_amplicon.fastq.gz` | complete amplicons of the length of a segment, which the references place on no segment |
  | `<name>.unplaced_fragment.fastq.gz` | the other reads the references place on no segment: reads that are not influenza, and influenza too far from the references (flucut does not tell these apart) |
- a read has one category, the first that applies in the order
  unplaced, `deletion`, `internal_5p`, `internal_3p`, then `terminal_5p` or
  `fragment`: a read internally primed at both ends is `internal_5p`. The
  `ol`/`or` tags still give the origin of each end
- the first five are the colours of the coverage plot of the report: a
  read is written there only if the references say which segment it is.
  A read with a primer at both ends whose probes did not map goes to
  `unplaced_amplicon`, even where its length is that of a segment, so
  that `<name>.terminal_5p.fastq.gz` holds influenza reads only
- command line example
  ```
  flucut --by-category -o trimmed barcode01/
  ```
- the seven files together hold the same reads as `<name>.fastq.gz`
  would.
- this option needs the references, i.e. it is incompatible with `-r off`

## Selecting the handling of special cases

Some parameters can be set to decide how to handle special cases.
These can be normally left to the default.

- `--deletions cut|keep|filter`: by default (`cut`) flucut will search for the junction
  in segments with internal deletions (e.g. from defective
  interfering particle genomes) and cut at the junction into two reads,
  to avoid misalignments by IRMA. If `keep` is chosen, reads will not be cut.
  If `filter` is chosen, reads containing deletions will be dropped
  (this can results in a lot of additional Ns in the consensus, though).
- `--chimeras cut|keep|filter`: by default (`cut`) flucut will cut reads containing
  multiple amplicons into its constituents. `--chimeras keep` writes them
  whole, without cutting, and `--chimeras filter` excludes them from the output
- `--internal-primers remove|keep`: by default (`remove`) the whole primer
  is removed at an end which is not confidently the end of a segment
  (internal priming, an end whose place is not known, or a primer of the
  other end of the scheme found where the read has none of its own), so that
  no primer base reaches the consensus there. `keep` leaves the conserved
  terminus of that primer (12 or 13 bases) in the read.
- `--tails remove|keep`: by default (`remove`) the tail of a primer and
  whatever lies outside it (adapters, barcodes) is removed at the ends
  where the primer is kept. `keep` leaves it in the read.
  Where a primer is removed, its tail and what lies outside it always go with it.
  With `--internal-primers keep --tails keep` the reads are written as they
  were read (apart from the other options, e.g. `--deletions`).
- `--unplaced keep|filter[-fragment|amplicon]`: by default (`-keep`) flucut outputs
  reads that it cannot categorize, since it does not find the primer in them;
  if `filter` is chosen, they will be excluded from the output; if `filter-fragment`
  is chosen, only those not compatible by size to a complete amplicon will be excluded (mostly
  not influenza at all); if `filter-amplicon` is chosen, only those of the size of
  an amplicon will be left out.

Filtered reads are still accounted for in the reports.
These options, and `--internal-primers keep` and `--tails keep`, need the references (not `-r off`).
  
## HA cleavage site and Markers

flucut locates in the reads the cleave site of HA and several markers, i.e. PB2 627 and 701 (replication in a mammalian host), PA 38
(baloxavir), NA 275 (oseltamivir), HA 226 and 228 (which receptors the virus
binds), M2 31 (the adamantanes). It will also report the length of the NA stalk, the C-terminus of
NS1 and the reading frame of PB1-F2.

Each position is found by a short conserved peptide directly beside it, which is searched in the read itself,
so no absolute position in the sequence is used and a virus whose numbering is shifted still gives the right results.

What is reported is a distribution, not a call: the marker, the reads it was read
from, and the share of those reads carrying each value, so that a marker
present in a part of the dataset is visible instead of being rounded away by a
consensus.

## Manuals

A comprehensive user manual is provided as PDF in `manual/flucut-manual.pdf`
(sources in `docs/manual`; `make manual` rebuilds it, requiring Sphinx and LaTeX).

Additionally, a technical manual describes the algorithms employed in flucut
as pseudocode, with further explanations and figures, and is provided as PDF
in `manual/flucut-methods.pdf` (sources in `docs/methods`.

## Supported primers

These are the supported primer schemes:
- `uni12-mbt13+ibv-ga2` (used when `-s auto` singles out no scheme): the
  primers of both types together, for a run which may hold samples of
  either;
- `uni12-mbt13`: the untailed degenerate Uni12 primer and the tailed
  Uni13 primer, the combination used in practice for influenza A;
- `mbt`: the tailed primers of the multisegment RT-PCR of influenza A;
- `uni`: the conserved termini of influenza A used as primers, without
  a tail;
- `opti`: the Opti1 primers of influenza A (Mena et al. 2016);
- `uni-inf`: the tailed universal primers Uni-12/Inf and Uni-13/Inf1 of
  influenza A;
- `ibv-ga2`: the universal IBV-GA2 primer cocktail of influenza B
  (Zhou et al. 2014), six pairs for the eight segments.

Several schemes joined by `+` are one scheme with the primers of each
(e.g. `opti+ibv-ga2`). `-s auto` (the default) chooses the scheme of
influenza A from the tails found directly in front of the conserved
termini in the first reads; the manual (chapter *The primers*) says how, and
what happens when no single scheme fits.

## SAM Tags

Unless `--no-tags` is given, tab-separated SAM-like
tags are appended to each read header line: `fs` (strand of the amplicon: `+`,
`-`, or `.` if no primer was found), `fl`/`fr` (the primer found at the
left/right end), `tl`/`tr` (bases removed at the start/end of the
read), `ni` (primer matches inside the read), `sp` (part `k/n` of a
read which was split, see below), `ff` (a Uni12-side primer found at the
right end, where it primed the 3' end of the amplicon); with references
also `ol`/`or`/`of` (origin of the end: terminal, internal or unknown),
`ml`/`mr`/`mf` (where the bases after the primer mapped:
reference:position:strand) and `ct` (the category of the read: `terminal_5p`,
`internal_5p`, `internal_3p`, `deletion`, `fragment`, `unplaced_amplicon`
or `unplaced_fragment`).

## Advanced user and developer options

Advanced user options:
- `--segment <s>`: for runs of one segment alone (e.g. `--segment HA`):
  classify the read ends against the references of that segment only
  (faster, no chance matches in the other segments);
- `--report-segment <s>`: show only one segment in the HTML report, by
  number or gene (e.g. `--report-segment HA`); the trimming does not
  change;
- `-w`: a primer must lie within this many bases of its end of the read
  (default 100; 10 on Illumina reads);
- `-m`: reads shorter than this after trimming are not written
  (default 50; 1 on Illumina reads, so that the two files of paired
  reads keep the same reads; primer dimers are never written);
- `--compress-level`: the gzip compression level of the outputs, 1 to
  12 (default 6; higher: smaller and slower; the outputs are compressed
  with libdeflate).
- `--resume`: resumes an interrupted run, or reconstruct the report

Developer option:
- `--exhaustive-search` aligns each read end to every reference, to
  check the index
- `--no-tags`: do not add SAM tags to the read header lines

Advanced build settings:
- `make SYSTEM_LIBS=1` uses the zlib and libyaml of the system instead of
the included ones

## Citation

A preprint describing flucut is being prepared. Come back in a week to get its title.

## License

ISC (see `LICENSE`).
