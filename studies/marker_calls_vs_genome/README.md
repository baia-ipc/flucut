# Marker calls against the genome

Where does flucut stop calling the subtype and the markers correctly?
This evaluation runs flucut on simulated samples whose genome is known and
compares what flucut reports with what the genome says: the subtype of the
HA and the NA, the nine markers of `metadata/markers.yaml` (PB2-627,
PB2-701, PA-38, NA-275, HA-226-228, M2-31, NA-stalk, NS1-tail, PB1-F2) and
the cleavage site of the HA. With samples of graded read depth and read
length it shows, for each marker, from which depth and length it is called
correctly.

## The expected value

`scripts/genome_truth.py` reads the expected value from the genome alone,
without flucut's code. It translates each segment in three frames, finds
the peptide beside the marker (its anchor, from `metadata/markers.yaml`)
and reads the window as `docs/manual/markers.rst` describes it. A residue
marker gives its residues; `NS1-tail` the last four residues before the
stop and the stop; `PB1-F2` the codons to the stop; `NA-stalk` the bases
between its two anchors; the cleavage site the eight residues before the
fusion peptide. An anchor may differ from its pattern in one residue
(`placement` says exact or approximate); if it is absent, found twice or
differs more, or the value it gives holds an ambiguity code (a codon with an N
or another code) or is counted to a stop that such a code precedes, the marker is `not placeable` in that genome. The markers
are those of influenza A: in an influenza B genome all are not placeable.

## Run

```bash
code/studies/marker_calls_vs_genome/run.sh \
    code/datasets/simulated_illumina_influenza_a/dataset.yaml \
    results/studies/marker_calls_vs_genome/simulated_illumina_influenza_a
```

| step | what it does |
|---|---|
| `truth` | `work/expected.tsv`: the expected value of each marker, for each genome |
| `positions` | `results/marker_positions.tsv`: where each marker lies on its segment in each genome (first and last base of the value read, counted from 1) |
| `run` | flucut on each sample (`JOBS` at a time, `THREADS` each); its summary and log are kept in `work/flucut/<sample>/`; a sample already read is kept, and the step can be started on several machines at once (the output directory must be on a shared file system): each takes the samples no other is reading; `results/flucut_build.tsv` gives its version and checksum |
| `compare` | `marker_calls.tsv` and `subtype_calls.tsv` |
| `summary` | the tables below |

The dataset needs the columns `sample`, `genome`, `genome_path` (the FASTA
of the eight segments), `factor` (base, depth, read_length or mixture),
`series` (yes for the genomes of the depth and read length series), `pairs`,
`read_length`, `reads_1`, `expected_subtype_ha`, `expected_subtype_na`,
and optionally `reads_2`, `flucut_options`, `flucut_dir` (an earlier flucut run of the sample, with its
`flucut_summary.json`, which `run` links instead of running flucut) and, for
a mixture,
`minor_genome`, `minor_genome_path`, `minor_subtype`, `minor_fraction`.
`settings.yaml` gives the number of pairs and the read length of the base
samples. The datasets of this evaluation are
`code/datasets/simulated_illumina_influenza_a/`, `..._b/`,
`simulated_illumina_circulating_strains/` (three genomes of 2025; a second
sheet of it runs flucut with the IRMA seed panel, `-r`, from the root of
the data tree) and `real_runs_consensus_after_flucut/` (104 Nanopore
samples and 29 public Illumina runs, with the consensus after flucut and
IRMA as genome).

## Results

`results/` of the output directory:

| file | what it holds |
|---|---|
| `marker_calls.tsv` | per sample and marker: expected value, placement, value called, reads, verdict, outcome; for a mixture also the expected value of the minor genome and the share of the reads carrying it |
| `marker_positions.tsv` | per sample and marker the genome has a place for: segment, first and last base of the value read |
| `segment_lengths.tsv` | per sample and segment: its length in the genome |
| `subtype_calls.tsv` | per sample: the subtype expected and named, the outcome for the HA and the NA, the second subtype flucut remarks |
| `marker_by_depth.tsv`, `marker_by_read_length.tsv` | outcomes per marker and number of pairs (series genomes, full read length) or read length (base number of pairs) |
| `marker_by_factor.tsv`, `subtype_by_factor.tsv` | outcomes per factor |
| `subtype_by_depth.tsv`, `subtype_by_read_length.tsv` | the subtype call of the series genomes |
| `smallest_complete.tsv` | per marker, the smallest number of pairs and read length from which every placeable series genome is correct |
| `mixtures.tsv` | per mixture: the subtype named and whether flucut remarks a second HA or NA subtype |

Outcomes: `correct` (the expected value), `wrong` (another value), `not
called` (flucut gives no value: too few reads, or no agreement), `not
placeable` (the genome has no place for the marker). `NA-stalk` and
`PB1-F2` are read over 276 and 429 bases from one read: with reads of at
most 151 bases they are not called, whatever the depth.

## Tests

    python -m pytest tests
