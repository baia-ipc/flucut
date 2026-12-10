# Subtype support by read class

flucut writes the reads of a sample by read class (5' terminal reads,
internally primed, internal deletions, other; `--by-category`). When
the subtype of a sample is in doubt - two methods or two reference sets
name it differently - the classes can be looked at one by one, as the
reads of two viruses in one barcode need not fall into the classes in
the same proportions. This evaluation aligns the reads of each class to a
panel of references of every subtype and measures which HA and NA
subtype they support.

It is meant for a few samples looked at closely, not for a whole run:
every read is aligned.

## Run

```bash
code/studies/subtype_support_by_read_class/run.sh \
    code/datasets/inhouse_conflicting_subtype_calls/dataset.yaml \
    results/studies/subtype_support_by_read_class/inhouse_conflicting_subtype_calls/<build>
```

| step | what it does |
|---|---|
| `flucut` | `flucut --by-category` on the reads of each sample, with its built-in references |
| `map` | every read of each class aligned to the whole panel (minimap2 `-x map-ont -c --secondary=no`); the best alignment of each read (highest score, then longest) gives its gene and subtype |
| `support` | the HA and the NA reads of each class aligned again to the references of one subtype at a time, so that each subtype is measured on its own and not only against the others |
| `sites` | the HA cleavage site read from the reads of each HA subtype (`settings.yaml`: the fusion peptide, and the fewest reads of a subtype) |
| `tables` | the tables below |

The subtype of a read is that of its best alignment: short reads and
reads of conserved stretches can be given the wrong subtype, so the
counts compare populations of reads rather than count a virus exactly.
The identities mix read error with the distance to the reference.

## What the dataset must give

`samples.tsv`: `sample` and `reads_1` (all the reads of the sample).
The resource `reference_panel`: the references, each titled with its
segment and subtype as GenBank titles are (`... (A/.../2023(H5N1))
segment 4 ...`), for instance flucut's built-in set. Several records per
HA and NA subtype keep a subtype from being chosen only because it is
the one candidate.

## Results

| file | content |
|---|---|
| `best_match_by_class.tsv` | per sample, read class, gene and subtype: the reads whose best alignment is of that subtype, their median identity and median share of the read aligned |
| `subtype_support.tsv` | per sample, read class, gene and candidate subtype: the reads that align to it at all, their share, median identity and share aligned, the record of the subtype most reads align to and the share of it covered at least ten times |
| `support/<sample>/<class>.<gene>.tsv` | the same, one file per sample, class and gene |
| `cleavage_sites.tsv` | per sample and HA subtype: the reads, those in which the fusion peptide is found, and each site read with its reads and share |
| `flucut_calls.tsv` | what flucut names: subtype, state, and for the HA and the NA the leading subtype and its reads, the second subtype and its reads (and whether remarked), the scattered reads, the distant reference, the flags |

`work/` holds the reads of each class (`flucut/`), the panel split by
subtype (`panel/`) and the alignments (`map/`, `support/`); they can be
made again.

## Scripts

| script | role |
|---|---|
| `scripts/split_panel.py` | the panel split by HA and NA subtype, `records.tsv` |
| `scripts/best_match.py` | the best alignment of each read |
| `scripts/subtype_support.py` | the reads of a class against each subtype alone |
| `scripts/read_sites.py` | the cleavage site read from the reads of each HA subtype |
| `scripts/tables.py` | the summary tables |

Tests: `make test` in `code/studies`.
