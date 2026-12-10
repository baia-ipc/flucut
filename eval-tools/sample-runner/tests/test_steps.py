"""The steps of a sample: their order, their commands, which are done."""

import os
import shlex

from sample_runner.settings import load_settings
from sample_runner.steps import Sample, steps_to_do

NAMES = ["raw_reads", "flucut", "irma_no_flucut", "irma_flucut",
         "references", "alignments", "classifier", "irma_comparison",
         "predictions", "site", "consensus_changes"]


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
    steps = {s.name: s for s in first.steps()}
    aligned = "out/runA/barcode01/alignments"
    assert f"-o {aligned}/references.fasta" in steps["references"].command
    assert "-r " in steps["references"].command     # the set given
    assert f"--alignments {aligned} --only-align" in \
        steps["alignments"].command
    assert steps["alignments"].output == f"{aligned}/alignments.json"
    classifier = steps["classifier"].command
    assert f"-r {aligned}/references.fasta --alignments {aligned}" in \
        classifier and "-n runA_barcode01 " in classifier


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
        if step.name in ("flucut", "irma_no_flucut", "references",
                         "alignments", "classifier"):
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


def test_paired_reads_have_no_classifier_steps(tmp_path, dataset):
    rows = (tmp_path / "samples.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    cols = head + ["reads_2", "flucut_options"]
    row = ["SRR1", "fastq", "reads/SRR1_1.fastq.gz", "", "",
           "reads/SRR1_2.fastq.gz", "-p illumina"]
    (tmp_path / "samples.tsv").write_text(
        "\t".join(cols) + "\n" + "\t".join(row) + "\n")
    sample = samples(dataset)[0]
    names = [s.name for s in sample.steps()]
    # the references are chosen from both files; the classifier is not run
    assert names == ["raw_reads", "flucut", "irma_no_flucut", "irma_flucut",
                     "references", "consensus_changes"]
    steps = {s.name: s.command for s in sample.steps()}
    assert "SRR1_1.fastq.gz && " in steps["raw_reads"]
    assert "flucut -p illumina -j" in steps["flucut"] or \
        "bin/flucut -p illumina -j" in steps["flucut"]
    assert steps["flucut"].endswith(
        "out/SRR1/reads/SRR1_1.fastq.gz out/SRR1/reads/SRR1_2.fastq.gz")
    assert ("FLU-minion ../reads/SRR1_1.fastq.gz ../reads/SRR1_2.fastq.gz "
            "SRR1_IRMA") in steps["irma_no_flucut"]
    assert "../flucut/SRR1_1.fastq.gz ../flucut/SRR1_2.fastq.gz " \
        "SRR1_flucut_IRMA" in steps["irma_flucut"]
    assert steps["references"].endswith(
        "out/SRR1/reads/SRR1_1.fastq.gz out/SRR1/reads/SRR1_2.fastq.gz")
    assert "--references out/SRR1/alignments/references.fasta" \
        in steps["consensus_changes"]
    assert "--classifier" not in steps["consensus_changes"]


def test_paths_with_spaces_stay_whole_in_every_command(tmp_path, dataset):
    rows = (tmp_path / "samples.tsv").read_text().replace(
        "reads/BC01", "my reads/BC 01")
    (tmp_path / "samples.tsv").write_text(rows)
    settings = load_settings(dataset)
    first = Sample(settings.dataset.samples[0], settings, "out dir")
    for step in first.steps():
        words = shlex.split(step.command)
        assert "out" not in words and "dir" not in words, step.name
        assert "my" not in words and "reads/BC" not in words, step.name
    join = shlex.split(first.steps()[0].command)
    assert join[2].endswith("my reads/BC 01.fastq.gz")
    assert join[3] == first.raw and " " in join[3]


def test_a_step_finds_the_programs_of_the_runners_environment(monkeypatch):
    import sys
    from sample_runner.step import environment
    monkeypatch.setenv("PATH", "/usr/bin")
    path = environment()["PATH"].split(":")
    assert path[0] == "/usr/bin"
    assert path[-1] == os.path.dirname(sys.executable)


def test_the_classifier_reads_the_parameters_of_the_irma_module(tmp_path):
    from sample_runner.steps import irma_parameter_file
    modules = tmp_path / "IRMA_RES" / "modules" / "FLU"
    (modules / "config").mkdir(parents=True)
    (modules / "init.sh").write_text("MIN_LEN=125\n")
    (modules / "config" / "FLU-minion.sh").write_text("MIN_LEN=150\n")
    irma = str(tmp_path / "IRMA")
    assert irma_parameter_file(irma, "FLU-minion").endswith(
        "config/FLU-minion.sh")
    assert irma_parameter_file(irma, "FLU").endswith("FLU/init.sh")
