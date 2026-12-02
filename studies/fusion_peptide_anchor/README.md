# Fusion-peptide anchor

flucut finds the haemagglutinin cleavage site beside the fusion peptide
that starts HA2: it looks for the peptide in the reference it chose for
the sample, takes the bases from its first codon as an anchor, and
searches that anchor in each read. The anchor finds the right place only
if the peptide occurs exactly once in the reference and its bases are
found nowhere else in it within the errors a read is searched with.

This evaluation measures both over panels of haemagglutinin records: how
often flucut builds an anchor, how often the peptide occurs more than
once, in how many records the anchor bases are found elsewhere as well,
and what the records without the peptide carry in its place. No reads are
measured; the panels are sequences, and the reads given to flucut are its
own test reads, because the anchors are built from the references before
any read is touched.

## Run

```bash
code/studies/fusion_peptide_anchor/run.sh \
    code/datasets/ha_reference_panels/dataset.yaml \
    results/studies/fusion_peptide_anchor/ha_reference_panels
```

| step | what it does |
|---|---|
| `scan` | flucut over each panel with `-D`, reading its report of the anchors: `results/anchors.tsv` and `results/anchor_records.tsv`; flucut's messages per panel in `logs/scan/<panel>.log` |
| `misses` | `results/anchor_misses.tsv`: what the records without the peptide carry in its place |

The flucut program is `bin/flucut` of the repository, or `FLUCUT`; the
test reads are `testdata/reads.fastq` of the repository.

## What the dataset must give

| column | |
|---|---|
| `sample` | the name of the panel (its subtype, where a panel is one subtype) |
| `panel_path` | a FASTA of haemagglutinin records |

Other columns of the dataset (the Entrez query a panel was downloaded
with, the day, the accession list) stay in the dataset and are not read
here.

## Results

`anchors.tsv`, one row per panel: the records in the file, how many
flucut built an anchor from, how many of those carry the peptide once and
how many carry it several times, how many give no site and for which of
the three reasons (the peptide is not in the record, the anchor reaches
past its end, the site would lie before its start), in how many the
anchor bases are found elsewhere as well, and how many records flucut did
not read as a haemagglutinin at all.

The last number is the difference between the records of the file and
what flucut said something about: a record whose description names
neither a segment nor the gene is not read as a haemagglutinin, and
flucut reports nothing about it.

`anchor_records.tsv`, one row per record flucut has something to say
about: how often the peptide occurs in it, whether an anchor was built,
why none was, and whether its bases occur elsewhere.

`anchor_misses.tsv`, one row per record without the peptide: its length,
its ambiguity codes, the window nearest to the peptide pattern, how many
of the pattern's fixed positions differ there, each difference with the
codon it is spelled with, and which of four reasons that is — ambiguity
codes, a lysine spelled AAA where the peptide has isoleucine (the mark of
an amplicon begun at the internal priming site), another spelling of the
peptide, or no peptide in the record.

Tests: `make test` in `code/studies`.
