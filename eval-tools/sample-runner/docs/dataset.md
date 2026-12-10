# The dataset file

sample-runner reads the same dataset file as the evaluations in
`code/studies` (`studies/lib/studylib/dataset.py`): a `dataset.yaml`
beside a table of samples. The table of samples is read beside
`dataset.yaml`. Every other path points into the data tree and is
absolute or relative to its root: `$FLUCUT_DATA`, else the first
directory above `dataset.yaml` holding both `datasets/` and
`processed/`, else the directory of `dataset.yaml`. This holds for the
path columns of the table (`reads_1`, `reads_2`, `truth`, every column
ending in `_dir` or `_path`), the programs of `tools:` and the reference
files of `pipeline:`.

## The samples (`samples:`)

A tab-separated table, one row per sample:

| column | meaning |
|---|---|
| `sample` | the sample's name; its outputs go to `<out>/<sample>/`, and a `/` in it makes subdirectories (`run1/barcode05`). Files are named after it with `_` for `/` (`run1_barcode05.fastq.gz`) |
| `reads_source` | `minknow_fastq_pass`: `reads_1` is a `fastq_pass/barcodeNN` folder, whose files are joined in the order of their batch number; `porechop`: `reads_1` is one FASTQ file; `fastq`: the same, for any FASTQ file (use it for paired reads) |
| `reads_1` | the raw reads (the first file of a pair) |
| `reads_2` | optional: the second file of a read pair. A paired sample goes through `raw_reads`, `flucut`, `irma_no_flucut`, `irma_flucut`, `references` (chosen from both files), `consensus_changes` and the steps of the arms (flucut and IRMA get both files; the classifier does not handle paired reads, so the steps from `alignments` to `site` are not run, and the codons are read on the references chosen) |
| `truth` | optional: a table of the true values of the sample, read by evaluations (a path from the data root, like `reads_1`) |
| `flucut_options` | optional: options added to the flucut command (`-p illumina`) |
| `irma_module` | optional: IRMA's module for this sample, in place of the `irma_module` setting (a dataset of Nanopore and Illumina runs: `FLU-minion`, `FLU`) |
| `irma_untrimmed_dir` | optional: IRMA on the raw reads, made elsewhere; used instead of running step `irma_no_flucut` (it does not depend on flucut) |
| `irma_full_templates_dir` | optional: IRMA on flucut's 5' terminal reads only, made elsewhere |
| `<step>_dir` | optional: where a step writes (`flucut_dir`, `irma_dir`, `alignments_dir`, `classifier_dir`, ..., `site_dir`, `consensus_dir`; see [outputs.md](outputs.md)); without it, under `<out>/<sample>/`. `collect` reads the site and consensus files from the same directories |
| `full_templates_differences_path` | optional: the positions where that run and IRMA on all of flucut's reads differ, classified elsewhere (`differences.tsv` of `studies/consensus_by_deletion_handling`) |

With both optional columns, the whole-genome comparison has a second
pair, `deletion_reads`, besides `trimming` (see
[outputs.md](outputs.md)). Other columns are left alone.

## The programs (`tools:`)

| name | what |
|---|---|
| `flucut` | optional: the flucut program to run. Default: the one built from this repository (`bin/flucut`, made by `make`); name a program to run another build, for example to reproduce a run |
| `irma` | the IRMA program |

Without `flucut`, sample-runner stops with `flucut is not built: run make
in <repository>, or name a program under tools: flucut` when the program
is missing. Either way, the flucut step writes `flucut/flucut_build.json`
beside the summary of each sample: the build (`flucut-<commit>`, with
`-dirty` when the sources differ from the commit or are newer than the
program; for a named program, its `flucut-<commit>` directory or its
path; `flucut-unknown-dirty` when git gives no commit), the program, its
`--version` and a checksum. The record is made for each sample just before
flucut starts, and the step fails if the program changed while flucut ran.

## The settings (`pipeline:`)

All are optional.

| setting | meaning | default |
|---|---|---|
| `irma_module` | IRMA's module | `FLU-minion` |
| `irma_tmpdir` | where IRMA works; a finished run left there (its move into place failed) is moved into place instead of running IRMA again | `/dev/shm` |
| `classifier_references` | the reference set `choose-references` picks each segment's reference from (`-r`) | flucut's current set |
| `adapt_references` | `true`: `choose-references --adapt`, each reference given the bases of the sample's reads; on simulated samples far from the reference set this finds many more of the internal primer ends. `false`: the records as they are | `true` |
| `residue_numbering` | a FASTA file of records the residues of the consensus changes are numbered on: each segment on the record whose protein aligns best to that of the chosen reference ([outputs.md](outputs.md)) | the chosen reference of each sample |
| `references_from_reads` | `true`: no classification; the codons are read on the references `choose-references` picks from the reads (as for paired reads, always so); needed for influenza B, which the classifier does not handle: give `classifier_references` the influenza B records | `false` |
| `markers_commit` | the commit of this repository whose `metadata/markers.yaml` gives the markers of the whole-genome comparison | `HEAD` |
| `long_indel` | arm: number. Per arm, the number of gap columns in a row from which its comparison with the raw reads counts a difference as a long gap, not as a changed position (`internal-primers-only: 1000` counts every gap run as a changed position) | 10 |
| `threads` | `flucut`, `irma` (IRMA's processes), `classifier` | 8, 6, 8 |
| `site` | the codon read in both IRMA runs (below); without it, no site step | none |
| `arms` | flucut run again with other options: a name and the options added to flucut for each (below) | none |

`arms:`

    pipeline:
      arms:
        internal-primers-only: >-
          --internal-primers remove --deletions keep --chimeras keep
          --tails keep --adapters none -m 1

Each arm adds three steps to a sample: `flucut_<arm>` (flucut on the raw
reads with the options of the sample, then those of the arm), `irma_<arm>`
(IRMA on the reads it wrote) and `consensus_<arm>` (the whole-genome
comparison, a pair named after the arm: IRMA on the raw reads against IRMA
on the reads of the arm; it needs the classification of the sample). They
write where the default run of the sample writes, with the arm in the place
of `default` in the directory: `processed/flucut-default/...` becomes
`processed/flucut-<arm>/...`, `processed/IRMA/flucut-default/...` becomes
`processed/IRMA/flucut-<arm>/...` and
`analyses/consensus-tables/IRMA-flucut-default/...` becomes
`analyses/consensus-tables/IRMA-flucut-<arm>/...`. A sample whose
directories do not hold that name writes under `<out>/<sample>/arms/<arm>/`.

`site:`

| key | meaning |
|---|---|
| `reference`, `record` | a FASTA file and the record whose longest open reading frame is the coding sequence |
| `gene` | IRMA's name of the gene (`HA`, `NA`, ...) |
| `residue` | the residue of the protein (Met = 1) whose codon is read |
| `motif` | optional: the first and last residue read around it |
| `codons` | optional: codons counted apart (the others are `other`) |
| `primed_codon`, `primer_window` | optional: a primer anneals inside the gene just before the codon; the reads starting at most `primer_window` (8) bases before the codon are counted, and those of them carrying `primed_codon` |
| `contig` | optional: the IRMA contig taken first when the gene has several (`A_HA_H5`) |

The table is `<gene>_site.tsv` in `site_dir` (default
`<out>/<sample>/site/`).

## Example: the I351K validation

The Nanopore samples of the laboratory
(`code/datasets/inhouse_nanopore/dataset.yaml`, outside the repository) read
HA residue 351, where the Uni12 primer anneals and writes AAA (K) for
ATA (I):

    tools:
      irma: /home/virology/users/jurre/software/irma-v1.4.0/flu-amd/IRMA
    pipeline:
      irma_module: FLU-minion
      irma_tmpdir: /dev/shm
      threads: {flucut: 8, irma: 6, classifier: 8}
      residue_numbering: references/inhouse_nanopore/segment_references/flu-a-references-v1.fasta
      site:
        reference: references/inhouse_nanopore/segment_references/h5_reference.fasta
        record: QB222559.1
        gene: HA
        residue: 351
        motif: [346, 352]
        codons: [AAA, ATA]
        primed_codon: AAA
        primer_window: 8
        contig: A_HA_H5

Run one sample of it:

    ./sample-runner run -v --only 20220629_Influenza_Run_39_Porechop/barcode32 \
        /home/baia/prj/flucut/code/datasets/inhouse_nanopore/dataset.yaml out
