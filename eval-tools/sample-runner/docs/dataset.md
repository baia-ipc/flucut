# The dataset file

sample-runner reads the same dataset file as the evaluations in
`code/studies` (`studies/lib/studylib/dataset.py`): a `dataset.yaml`
beside a table of samples. Paths are absolute or relative to the
directory of `dataset.yaml`.

## The samples (`samples:`)

A tab-separated table, one row per sample:

| column | meaning |
|---|---|
| `sample` | the sample's name; its outputs go to `<out>/<sample>/`, and a `/` in it makes subdirectories (`run1/barcode05`). Files are named after it with `_` for `/` (`run1_barcode05.fastq.gz`) |
| `reads_source` | `minknow_fastq_pass`: `reads_1` is a `fastq_pass/barcodeNN` folder, whose files are joined in the order of their batch number; `porechop`: `reads_1` is one FASTQ file; `fastq`: the same, for any FASTQ file (use it for paired reads) |
| `reads_1` | the raw reads (the first file of a pair) |
| `reads_2` | optional: the second file of a read pair. A paired sample goes through `raw_reads`, `flucut`, `irma_no_flucut` and `irma_flucut` only (flucut and IRMA get both files; the classifier does not handle paired reads, so the steps after it are not run) |
| `truth` | optional: a table of the true values of the sample, read by evaluations (a path from the data root, like `reads_1`) |
| `flucut_options` | optional: options added to the flucut command (`-p illumina`) |
| `irma_untrimmed_dir` | optional: IRMA on the raw reads, made elsewhere; used instead of running step `irma_no_flucut` (it does not depend on flucut) |
| `irma_full_templates_dir` | optional: IRMA on flucut's full templates only, made elsewhere |
| `<step>_dir` | optional: where a step writes (`flucut_dir`, `irma_dir`, `alignments_dir`, `classifier_dir`, ...; see [outputs.md](outputs.md)); without it, under `<out>/<sample>/` |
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
| `markers_commit` | the commit of this repository whose `metadata/markers.yaml` gives the markers of the whole-genome comparison | `HEAD` |
| `threads` | `flucut`, `irma` (IRMA's processes), `classifier` | 8, 6, 8 |
| `site` | the codon read in both IRMA runs (below); without it, no site step | none |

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

The table is `<out>/<sample>/site/<gene>_site.tsv`.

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
      site:
        reference: references/h5_reference.fasta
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
