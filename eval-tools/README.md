# eval-tools

Generic tools that measure **results** of flucut: what came out, how it
compares, what the reads say. They work on any influenza A amplicon
dataset, ours or anyone else's. (How fast and how heavy flucut is, is
measured in [`../benchmark/`](../benchmark/README.md); evaluations that
need a particular set of datasets are in [`../studies/`](../studies/README.md).)

| package | what it does |
|---|---|
| [amplicon-classifier](amplicon-classifier/README.md) | maps every read to complete segment references and classifies each amplicon end and each amplicon from the alignment; writes the per-read table the others read |
| [predictions-eval](predictions-eval/README.md) | compares flucut's predictions (the tags of its reads, its summary) with the classification, and flucut's subtype with IRMA's |
| [read-simulation](read-simulation/README.md) | simulates amplicon reads with the origin of every base known, and scores the trimmed reads, an IRMA consensus and the read ends flucut classified against that truth |
| [deletion-reads](deletion-reads/README.md) | which reads are deletion reads under which rule, where the junctions lie and what the search costs; microhomology and recurrence of junctions |
| [irma-before-after](irma-before-after/README.md) | compares IRMA runs before and after flucut by the classes of the reads they assembled; corrects a consensus by read class |
| [sample-runner](sample-runner/README.md) | runs flucut, IRMA before and after flucut and the packages above over the samples of a dataset file, resuming where it left off, and collects the per-sample outputs into tables |
| [run-progress](run-progress/README.md) | keeps the progress of a long batch of units on disk, over several machines and interruptions, and shows it as a page that reloads itself |

Each package is a directory with its command, its Python package, an
`environment.yml`, `docs/` and `tests/`. They are used from where they
are: a command finds the packages it imports next to it. Sequence work
(FASTA, reverse complement, translation) uses Biopython; none of them
keeps its own codon table.

## How the data flows

    reads ──► amplicon-classifier ──► classifier/<sample>/
                                        reads.tsv.gz             per read
                                        classifier_summary.json  per sample
                                        references.fasta
                     │
         ┌───────────┴──────────────────────────┐
         ▼                                      ▼
    predictions-eval                       irma-before-after
      + flucut's reads, its summary          + IRMA runs before, after
      → predictions_summary.json             → irma_summary.json
                    ◄──── IRMA subtypes ─────  (optional, -i)

The reads are mapped once. The comparison packages read the per-read
table and the summary and never repeat the mapping or the
classification; predictions-eval reads irma-before-after's summary for
the subtypes IRMA assembled. Python imports go one way only:
`predictions_eval` and `irma_before_after` import `amplicon_classifier`;
`irma_before_after` imports `predictions_eval` only to read flucut's
tags (`correct -f`).

sample-runner runs the three, with flucut and IRMA, on every sample of a
dataset file: it calls their commands and imports none of them (only the
logging helper of `amplicon_classifier`).

## Quick start: one sample, all three

    conda activate irma-before-after     # runs all three
    amplicon-classifier/amplicon-classifier -j 16 -o out/classifier s1.fastq.gz
    irma-before-after/irma-before-after compare -c out/classifier \
        -o out/irma -b irma/s1_IRMA -a irma/s1_flucut_IRMA
    predictions-eval/predictions-eval -c out/classifier -o out/predictions \
        -f trimmed/s1.fastq.gz -s trimmed/flucut_summary.json -i out/irma

## Where each part of the combined post hoc check went

The three packages were made from one program (`code/posthoc`,
`flucut-posthoc`), which mapped, classified and compared in one pass and
wrote one report. Each part now lives where its question is answered.

| part | package |
|---|---|
| `seqio.py`, `references.py`, `mapping.py`, `primers.py`, `amplicons.py`, `offtarget.py`, `origins.py`, `plots.py`, `html.py`, `style.py` | amplicon-classifier (the last three are the report helpers all three use) |
| `analysis.py`, `pipeline.py`, `summary.py` | amplicon-classifier, without the per-read comparisons, which move below |
| `subtype.py` | the mapping's subtype: amplicon-classifier; flucut's against it: predictions-eval (`subtype.py`); IRMA's: irma-before-after (`irma.py`) |
| `flucut_tags.py` | predictions-eval: reading the tags (`flucut_tags.py`), the comparison of a read (`compare.py`), the names (`flucut_names.py`) |
| `flucut_summary.py`, `agreement.py`, `report_agreement.py`, `report_compare.py` (flucut tables), `overview.py`, `segment_coverage.py` | predictions-eval |
| `report_subtype.py` | the mapping's columns: amplicon-classifier; the verdict and flucut's and IRMA's columns: predictions-eval |
| `irma.py`, `report_compare.py` (IRMA cards) | irma-before-after |
| `report.py`, `report_details.py`, `report_segments.py` | amplicon-classifier; the strip of a segment takes what a comparison adds (flucut's coverage and numbers, IRMA's depth lines and consensus notes) |
| command `flucut-posthoc` | `amplicon-classifier`; its `-f`, `-s`, `-g` go to `predictions-eval`, its `-i` to `irma-before-after compare -b/-a` |
| command `flucut-posthoc-overview` | `predictions-eval-overview` (it takes predictions-eval output directories) |
| `reads.tsv.gz` | amplicon-classifier, with three more columns (`template_from`, `template_to`, `parts`) so that the comparisons need nothing else |
| `posthoc_summary.json` | `classifier_summary.json` (the members it shares keep their names), `predictions_summary.json` (`flucut`, the predicted coverage, the subtype verdict), `irma_summary.json` (`irma`) |
| report: verdicts, agreement by measure and by segment, subtype verdict, flucut's bars, flucut reads at the sites, the coverage flucut predicts, the comparison tables | predictions-eval |
| report: the sample measured, the subtype of the mapping, reads, sites, segments, all measured numbers | amplicon-classifier |
| report: reads assembled by IRMA, depth lines and consensus of IRMA on the strips, the consensus columns of the references table, the runs' tables | irma-before-after |
| tests | with the code they test; the shared helpers are `amplicon-classifier/tests/testing.py` |

What the combined report lacked and the packages add: the change of the
consensus after flucut (irma-before-after `compare`) and the consensus
correction (`correct`).
