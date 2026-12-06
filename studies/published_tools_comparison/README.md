# flucut against published tools

Do flucut's marker and cleavage-site calls agree with those of published
tools? The same samples are read by flucut, from the reads, and by three
tools, from the IRMA consensus of the same samples:

- **FluMut** (with its database FluMutDB): the residue at each position
  of its database, for all eight segments, and its checks (truncations,
  frameshifts). It runs through its Python API, because the table of its
  command line leaves out the positions where it detects no marker (for
  example PB2-701, PA-38 and HA 228).
- **Nextclade**, with its H5 haemagglutinin dataset: the residues 226-228
  (H3 numbering) and the polybasic cleavage-site flag. Its seasonal
  datasets do not work on H5 samples and are left out.
- **the cleavage-site script of Nextstrain**
  (`scripts/annotate-ha-cleavage-site.py` of the avian-flu repository):
  furin site present, absent or missing data, on the haemagglutinin
  aligned to an H5 reference (augur and mafft). It is also run on the
  unaligned haemagglutinin, to see what the alignment changes.

Nothing is assembled and flucut is not run: its calls are read from its
output named by the dataset. flucut makes no clade call, so none is
compared.

## What is compared

| marker | read at | by |
|---|---|---|
| PB2-627, PB2-701, PA-38, NA-275, M2-31 | the same position | FluMut |
| HA-226-228 | the same three residues | FluMut, Nextclade |
| NS1-tail, PB1-F2 | a truncation of the protein, not a position | FluMut's truncation check |
| HA cleavage site | the site | the script, Nextclade's polybasic flag |
| NA-stalk deletion | | no tool (`results/coverage.tsv`) |

flucut is read in two ways: its **call from the reads** (reported when
its verdict is `firm` or `confirm`; `too few reads` is not reported and is
counted apart), and, when the dataset gives `consensus_markers`, its
**reader applied to the same consensus** the tools read. Each marker of
each sample falls into one category:

| category | meaning |
|---|---|
| `agree` | both read the position, with the same residue |
| `disagree` | both read it, with different residues |
| `only_flucut` | flucut reads it, the tool does not (a gap or a residue it cannot read) |
| `only_tool` | the tool reads it, flucut does not |
| `neither` | neither reads it |

Most disagreements come from a frameshift in the consensus: the tool
reads a shifted sequence after an insertion or a deletion that IRMA
called. So each reading is also marked with whether the tool itself warns
of a frameshift in that protein before the position (the start of the
frameshift is at most `frameshift_margin_nt` nucleotides after the codon),
and the counts are given for all samples, for the samples without such a
warning and for those with one.

## Run

```bash
code/studies/published_tools_comparison/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/published_tools_comparison/inhouse_nanopore
```

`run.sh` without arguments lists the steps; the common options and the
output folder are described in [`../README.md`](../README.md). The tools
come from their own conda environment, made once:

```bash
mamba env create -p .conda/published_tools \
    -f code/studies/published_tools_comparison/envs/published_tools.yml
```

`run.sh` finds it at `.conda/published_tools` beside the repository, or at
`PUBLISHED_TOOLS_ENV`. `THREADS` sets the threads of Nextclade and augur.
The avian-flu repository is cloned once, for example

```bash
git clone https://github.com/nextstrain/avian-flu tools/avian-flu
```

| step | what it does |
|---|---|
| `inputs` | the amended consensus of every sample as FASTA (`work/input/`, headers `<sample>_<segment>` with `/` of the sample name written `_`), `results/samples.tsv`, and flucut's calls (`results/flucut_marker_calls.tsv`, `flucut_cleavage_calls.tsv`) |
| `flumut` | FluMut's residue at every position of its database and its checks (`work/flumut/`) |
| `nextclade` | Nextclade on the haemagglutinin (`work/nextclade/`) |
| `avian_flu` | the script on the aligned and on the unaligned haemagglutinin (`work/cleavage/`) |
| `markers` | the comparison at the same positions |
| `truncation` | NS1-tail and PB1-F2 against FluMut's truncation check |
| `cleavage` | the cleavage site |
| `coverage` | the markers each tool is compared on |
| `versions` | `results/versions.tsv` and `results/tools_environment.txt`: the tools, the Nextclade dataset tag, the avian-flu commit, the exact packages |

## Outputs (`results/`)

| table | content |
|---|---|
| `agreement.tsv` | the counts of each category, per tool, marker, flucut reading and subset of the samples (`all`, `no_frameshift`, `frameshift`); `compared` is `agree` plus `disagree`; `tool_no_result` counts the samples a tool gave no result for, `too_few_reads` those among `only_tool` and `neither` for which flucut had too few reads |
| `marker_residues.tsv` | one row per sample and marker: flucut's value from the reads and from the consensus, the residues FluMut and Nextclade read at the same position |
| `marker_comparison.tsv` | one row per tool, marker, flucut reading and sample, with its category and the frameshift warning |
| `differences.tsv` | the rows of the table above that are neither `agree` nor `neither` |
| `truncation_markers.tsv`, `truncation_summary.tsv` | per sample, flucut's value and reading (truncated or full) beside FluMut's stop and frameshift; the samples counted by the two readings |
| `cleavage_comparison.tsv` | per sample: flucut's `reads_as` and verdict, the script's call and site (aligned and unaligned) and Nextclade's motif and polybasic flag |
| `cleavage_tally.tsv` | the samples by the calls of two methods: flucut against the script (with and without the verdict), flucut against Nextclade, the script against Nextclade, the script aligned against unaligned |
| `coverage.tsv` | the markers of flucut, and for each tool the position or check it is read at, or `-` |
| `samples.tsv`, `versions.tsv` | the samples (key, subtype of flucut, segments of the IRMA run) and the tools |

The report `study_report.html` of the output folder shows the same.

## Reading the results

- A marker covered by a tool counts as covered only when this evaluation
  compares it; `coverage.tsv` lists exactly that.
- A low agreement at one position with most disagreements in the
  `frameshift` subset says the consensus is shifted there, not that the
  residue is called differently; compare the rate of `no_frameshift`.
- The script is meant for aligned, in-frame sequences. A call of `absent`
  or `missing data` on a sample flucut reads as multibasic is a sign of a
  shifted or truncated haemagglutinin consensus; the unaligned run shows
  whether the alignment is the cause.
- Nextclade's table gives a residue only when the haemagglutinin aligns;
  a sample it cannot align is `tool_no_result`.

## Settings

`settings.yaml` gives the dataset columns read (`flucut_dir`, `irma_dir`),
the segment names, the verdicts that count as reported, the pair and status
of `consensus_markers`, the frameshift margin, the position or residues of
each marker for each tool (`markers`), the rule of each truncation marker
and the cleavage site (script and reference, inside the avian-flu folder).

## What the dataset must give

| | |
|---|---|
| columns | `sample` and the two folders the settings name: `flucut_dir` (with `flucut_summary.json`; its first group is read) and `irma_dir` (with `amended_consensus/*_<n>.fa`, n the segment number) |
| `tools` | `nextclade_dataset` (a Nextclade dataset directory, H5 haemagglutinin), `avian_flu` (a clone of the avian-flu repository) |
| `resources` (optional) | `consensus_markers`: flucut's marker calls on the IRMA consensus (sample-runner's table of that name: `pair`, `sample_id`, `marker`, `value_after`, `status_after`); without it only the reading from the reads is compared |

## Choices

- A sample name is written to the tools with its `/` replaced by `_`.
- The first group of `flucut_summary.json` is read when it holds several.
- A frameshift counts as before a position up to 20 nucleotides after its
  codon (`frameshift_margin_nt`); for Nextclade the position is its
  first residue of the marker in its own translation.
- NS1-tail counts as truncated when fewer than four residues come before
  the stop (the PDZ-binding motif is lost); PB1-F2 when it is shorter than
  the length of the reference.

Tests: `make test` in `code/studies`.
