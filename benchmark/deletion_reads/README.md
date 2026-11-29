# Deletion reads: timings and the DI simulation arms

The diagnostics of how flucut decides that a read carries an internal
deletion are in [eval-tools/deletion-reads](../../eval-tools/deletion-reads/README.md).
Here:

| Script | What it does |
|---|---|
| `time-builds.sh` | flucut builds timed against each other, as the timings of the comparison of trimmers |
| `run-dip-simulation-arms.sh` | the arms of the DI simulation (`studies/consensus_by_deletion_handling` on `datasets/simulated_nanopore_di_mixtures`) for some of its samples with another flucut |

Each script states its usage at its top.
