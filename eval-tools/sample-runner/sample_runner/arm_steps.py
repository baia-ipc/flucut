"""The arms of a dataset: flucut run on the raw reads with other options,
each with IRMA on the reads it wrote and the comparison of its consensus
with that of IRMA on the raw reads.

The dataset file names the arms in `pipeline: arms:` (settings.py), a
name and the options added to flucut. For each arm a sample has the steps
flucut_<arm>, irma_<arm> and consensus_<arm>. Each writes where the
default run of the sample writes, with the name of the arm in the place
of `default` in the directory (processed/flucut-default/... becomes
processed/flucut-<arm>/..., processed/IRMA/flucut-default/... becomes
processed/IRMA/flucut-<arm>/..., analyses/consensus-tables/
IRMA-flucut-default/... becomes analyses/consensus-tables/
IRMA-flucut-<arm>/...); a sample whose directories do not hold that name
writes under <output-dir>/<sample>/arms/<arm>/. The comparison is a pair
of the whole-genome comparison (outputs.md) named after the arm, whose
first run is IRMA on the raw reads.
"""

import os

from sample_runner.consensus_pairs import LONG_INDEL
from sample_runner.step import COMMAND, PYTHON, Step, exists, q

DEFAULT_NAME = "flucut-default"


def arm_dir(path: str, arm: str, fallback: str) -> str:
    """<path> with the directory named flucut-default (or
    IRMA-flucut-default) renamed after <arm>; <fallback> if there is none."""
    parts = path.split(os.sep)
    for i, part in enumerate(parts):
        if part in (DEFAULT_NAME, "IRMA-" + DEFAULT_NAME):
            parts[i] = part.replace("default", arm)
            return os.sep.join(parts)
    return fallback


def arm_steps(sample) -> list[Step]:
    """The flucut run of each arm and IRMA on the reads it wrote."""
    steps = []
    for arm, options in sample.settings.arms.items():
        place = os.path.join(sample.base, "arms", arm)
        flucut_dir = arm_dir(sample.flucut_dir, arm, place + "/flucut")
        irma_dir = arm_dir(sample.irma_flucut, arm, place + "/irma")
        end1, end2 = ("_1", "_2") if sample.paired else ("", "")
        reads = f"{flucut_dir}/{sample.name}{end1}.fastq.gz"
        reads2 = f"{flucut_dir}/{sample.name}{end2}.fastq.gz" \
            if sample.paired else ""
        steps.append(sample.flucut_step(f"flucut_{arm}", flucut_dir,
                                        options))
        steps.append(sample.irma_step(f"irma_{arm}", reads, irma_dir,
                                      reads2))
    return steps


def arm_consensus_steps(sample) -> list[Step]:
    """The comparison of each arm with the raw reads, from the
    classification of the sample."""
    s, steps = sample.settings, []
    for arm in s.arms:
        place = os.path.join(sample.base, "arms", arm)
        irma_dir = arm_dir(sample.irma_flucut, arm, place + "/irma")
        out = arm_dir(sample.consensus_dir, arm, place + "/consensus")
        steps.append(Step(
            f"consensus_{arm}",
            f"{PYTHON} {q(COMMAND)} consensus -v "
            f"--sample {q(sample.sid)} {sample.chosen()} "
            f"--markers-commit {q(s.markers_commit)} "
            f"--numbering {q(s.residue_numbering)} "
            f"--long-indel {s.long_indel.get(arm, LONG_INDEL)} "
            f"{q(out)} {q(arm + '=' + sample.irma_raw + ',' + irma_dir)}",
            sample._log(f"consensus_{arm}"), f"{out}/segments.tsv",
            exists))
    return steps
