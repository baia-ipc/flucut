"""The steps of a sample: their order, their commands, which are done."""

import os

from sample_runner.settings import load_settings
from sample_runner.steps import Sample, steps_to_do

NAMES = ["raw_reads", "flucut", "irma_no_flucut", "irma_flucut",
         "classifier", "irma_comparison", "predictions", "site",
         "consensus_changes"]


def samples(dataset, outdir="out"):
    s = load_settings(dataset)
    return [Sample(r, s, outdir) for r in s.dataset.samples]


def test_steps_and_paths(dataset):
    first = samples(dataset)[0]
    assert [s.name for s in first.steps()] == NAMES
    assert first.name == "runA_barcode01"
    assert first.raw == "out/runA/barcode01/reads/runA_barcode01.fastq.gz"
    irma = first.steps()[2].command
    assert "NSLOTS=2 TMPDIR=/scratch" in irma
    assert "FLU-minion ../reads/runA_barcode01.fastq.gz " \
        "runA_barcode01_IRMA" in irma
    classifier = first.steps()[4].command
    assert "-n runA_barcode01 -r " in classifier


def test_full_templates_pair_only_where_given(tmp_path, dataset):
    first, second = samples(dataset)
    assert first.consensus_pairs().count("=") == 1
    assert second.consensus_pairs().count("=") == 1   # no such directory
    os.makedirs(tmp_path / "full")
    assert "deletion_reads=" in second.consensus_pairs()


def test_raw_reads_only_while_a_step_needs_them(tmp_path, dataset,
                                               monkeypatch):
    monkeypatch.chdir(tmp_path)
    first = samples(dataset)[0]
    assert steps_to_do(first)[0].name == "raw_reads"
    for step in first.steps():
        if step.name in ("flucut", "irma_no_flucut", "classifier"):
            os.makedirs(os.path.dirname(step.output), exist_ok=True)
            with open(step.output, "w") as handle:
                handle.write('{"running": false}')
    names = [s.name for s in steps_to_do(first)]
    assert "raw_reads" not in names and "irma_flucut" in names


def test_only_the_steps_asked_for_and_the_raw_reads_kept(tmp_path, dataset,
                                                        monkeypatch):
    from sample_runner import runner
    from sample_runner.steps import Step
    monkeypatch.chdir(tmp_path)
    first = samples(dataset)[0]
    only = ("raw_reads", "flucut")
    assert [s.name for s in steps_to_do(first, only)] == list(only)
    ran = []

    def fake_run(step):             # the output of each step, as it ends
        ran.append(step.name)
        os.makedirs(os.path.dirname(step.output), exist_ok=True)
        with open(step.output, "w") as handle:
            handle.write('{"running": false}')
        return True
    monkeypatch.setattr(Step, "run", fake_run)
    assert runner.process(first, {"done": 0}, 1, only=only)
    assert ran == ["raw_reads", "flucut"]
    assert os.path.exists(first.raw)          # kept for the other steps
    assert steps_to_do(first, only) == []
