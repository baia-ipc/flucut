# DIPScan's simulated mixtures

Simulated paired Illumina reads of influenza published with DIPScan (Da
Silva et al., PLoS Comput Biol 2026, doi 10.1371/journal.pcbi.1014115):
reads simulated with ReSeq from the consensus of real samples, a
full-length genome mixed with the same genome carrying one internal
deletion in PB2, PB1 or PA and 1 to 10 substitutions. Paired reads of up
to 151 bases of fragments along the segments; they contain no primer.

| subset | samples | read pairs per sample | source |
|---|---|---|---|
| `bundled` | 1 (H3N2, 30% deletion reads) | 400,000 | the test data of DIPScan, `tools/dipscan/dipscan/test_data/` |
| `simulated_1pc` | 150: 15 genomes x 10 mixtures | 50,000 | `Simulated_Data_1pc.tar.gz`, Zenodo 10.5281/zenodo.20511452 |
| `simulated_10pc` | the same 150 | 500,000 | `Simulated_Data_10pc.tar.gz`, same record |

The mixtures go from 0 to 90% of the reads from the genome with the
deletion; a sample is labelled `<genome>_<full>-<deleted>` (`100-0` has no
deletion). The genomes are 5 H1N1, 5 H3N2 and 5 B/Victoria. The
evaluation that uses this dataset is
`code/studies/deletion_detection_vs_dipscan`.

## Files

| path | what it is |
|---|---|
| `dataset.yaml` | the dataset file: samples, the deletions, the programs of DIPScan |
| `samples.tsv` | one row per sample, written by `make_samples.py` |
| `deletions.tsv` | the deletion simulated in each genome (the truth), written by `make_deletions.py` |
| `reads/Simulated_Data_1pc/`, `reads/Simulated_Data_10pc/` | the unpacked archives: per sample `<label>_R1.fastq.gz` and `_R2` |
| `reads/*.tar.gz`, `reads/zenodo_20511452_files.tsv` | the archives as downloaded (27 Nov 2026), and the file list of the record with sizes and MD5 sums |
| `publication/dipscan_analysis/` | DIPScan's analysis repository, Zenodo 20511607 (`dipscan_analysis-v0.2.zip`, MD5 fe7e4cbc280ee77145b814257e05fa92), unpacked: references, simulation scripts and consensus sequences, the outputs of the other tools, the real-sample curation |
| `publication/paper/` | the paper's supplement (S1 Appendix, journals.plos.org) and full text (PMC13395379, NCBI E-utilities), 27 Nov 2026 |
| `publication/md5sums.txt` | MD5 of every file under `publication/` (`md5sum -c` from there) |
| `publication/README.md` | what the publication holds (the simulated and real data, the curation, the outputs of other tools), what is public and where it is here, and what could not be found |

## samples.tsv

| column | meaning |
|---|---|
| `sample` | `<subset>_<label>` |
| `subset` | `bundled`, `simulated_1pc` or `simulated_10pc`; a subset is one DIPScan run |
| `label` | the name in the archive and in DIPScan's run |
| `genome`, `subtype` | the genome simulated from and its subtype |
| `delvg_read_share` | share of the reads from the genome with the deletion |
| `reads_1`, `reads_2` | the reads |
| `reference_path` | the reference genome DIPScan maps to (H1N1, H3N2, or B/Austria/1359417/2021 for B/Victoria) |
| `consensus_path` | the bundled sample only: the consensus DIPScan corrects |
| `dipscan_dir` | DIPScan's output of the subset (commit 2c02213; 23 min for `simulated_1pc`, 2 h 9 min for `simulated_10pc` on 6 processors), in `results/studies/deletion_detection_vs_dipscan/dipscan_simulated_mixtures/dipscan/` |
| `flucut_options` | `-p illumina` |

## The truth: deletions.tsv

The deletions depend on DIPScan's publication. For the 11 genomes of its
truth table (`other_tools/truth.tsv` of the analysis repository) the
positions are those of the table, on the reference genome
(`coordinates` = `reference`). The archives hold 4 more genomes, not in
that table: deletions of 48, 56 and 137 bases (DIPScan looks for 150 or
more) and one of nearly the whole segment (bases 8-2177). Their positions
come from repeating the seeded draw of the repository's
`simulations/random_dips.py` on the consensus they were simulated from,
and are on that consensus (`coordinates` = `consensus`); the same draw
gives the positions of the other 11 to within 10 bases. The number of
substitutions is the seeded draw of `simulations/random_mutations.py`.

```bash
python make_deletions.py \
    publication/dipscan_analysis/pasteur-cnrvir-dipscan_analysis-97bdf63 \
    > deletions.tsv
python make_samples.py > samples.tsv
```

Four deletions differ by 1-10 bases between `truth.tsv` and Table A of
the paper's supplement (202503290, 202503279, 202503291, 202503324); the
table is what DIPScan's own benchmark reads, and is used here.

## Fetching

```bash
code/studies/lib/fetch/fetch_zenodo_files.sh 20511452 reads \
    Simulated_Data_1pc.tar.gz Simulated_Data_10pc.tar.gz
code/studies/lib/fetch/fetch_zenodo_files.sh 20511607 publication/dipscan_analysis
```

Not downloaded: `Simulated_Data.tar.gz` of the same record, the same
samples with 5,000,000 read pairs (35,587,764,656 bytes, MD5
79e8e9c16000fc217225f413065c5976). Licences: CC BY 4.0 for the article
and the Zenodo records.
