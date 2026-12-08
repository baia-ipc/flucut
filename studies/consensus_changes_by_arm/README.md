# Consensus changes by arm

flucut's default run changes the IRMA consensus at some positions. Two
things it does can cause that: it removes the primer bases written into
the reads of internally primed amplicons, and it cuts the reads with an
internal deletion at the junction. This evaluation tells which of the two
a change belongs to, from two more runs of flucut (the *arms*), each doing
one of the two things and nothing else:

| arm | flucut options added |
|---|---|
| `internal-primers-only` | `--internal-primers remove --deletions keep --chimeras keep --tails keep --adapters none -m 1` |
| `deletions-only` | `--internal-primers keep --deletions cut --chimeras keep --tails keep --adapters none -m 1` |

IRMA is run on the reads of each arm, and its consensus is compared with
that of IRMA on the raw reads, as the default run's is (the pair
`trimming`). The arms are made by [sample-runner](../../eval-tools/sample-runner/README.md)
(`pipeline: arms:` in the dataset file); their reads are in
`processed/flucut-<arm>/`, their IRMA runs in `processed/IRMA/flucut-<arm>/`
and their comparisons in `analyses/consensus-tables/IRMA-flucut-<arm>/`.

A change of the default run (the same segment, position in the consensus
of the raw reads, call before and call after) is attributed to

- `internal priming` if the arm that only removes internal primers makes it
  and the other does not;
- `deletion cutting` in the opposite case;
- `both` if both arms make it;
- `neither` if no arm does: something else the default run does (the
  adapters, the reads cut as chimeras, the tails), or IRMA's own variation
  between two runs.

The changes an arm makes which the default run does not are listed apart
(`arm_only_changes.tsv`). Nothing is trimmed, mapped or assembled here.

## Run

```bash
code/studies/consensus_changes_by_arm/run.sh \
    code/datasets/inhouse_nanopore/dataset.yaml \
    results/studies/consensus_changes_by_arm/inhouse_nanopore

code/studies/consensus_changes_by_arm/run.sh \
    code/datasets/public_nanopore_runs/dataset.yaml \
    results/studies/consensus_changes_by_arm/public_nanopore_runs
```

| step | what it does |
|---|---|
| `attribute` | `results/attributed_changes.tsv`: a row for each change of the default run, with the call, the residue, the cause the reads show and the attribution; `arm_only_changes.tsv`; `samples_without_tables.tsv` |
| `summary` | the changes counted by attribution and kind (`attribution_by_kind.tsv`), by gene (`attribution_by_gene.tsv`), and those only of an arm (`arm_only_by_kind.tsv`) |

The dataset gives `sample` and `consensus_dir` for each sample (the tables
of the default run, in a directory named `IRMA-flucut-default`).
`settings.yaml` names the pair and the two arms.
