"""The arms: flucut with other options, IRMA on its reads, the comparison
with the raw reads; the places they write to."""

import os

from sample_runner.arm_steps import arm_dir
from sample_runner.settings import load_settings
from sample_runner.steps import Sample, step_names, steps_to_do

OPTIONS = "--internal-primers remove --tails keep -m 1"


def with_arms(dataset):
    with open(dataset, "a") as handle:
        handle.write(f"  arms:\n    only-priming: \"{OPTIONS}\"\n")
    return load_settings(dataset)


def test_the_directory_of_an_arm_is_named_after_it():
    assert arm_dir("processed/flucut-default/raw/set/r1", "x", "f") == \
        "processed/flucut-x/raw/set/r1"
    assert arm_dir("processed/IRMA/flucut-default/set/r1", "x", "f") == \
        "processed/IRMA/flucut-x/set/r1"
    assert arm_dir("analyses/consensus-tables/IRMA-flucut-default/set/r1",
                   "x", "f") == \
        "analyses/consensus-tables/IRMA-flucut-x/set/r1"
    assert arm_dir("elsewhere/r1", "x", "f") == "f"


def test_an_arm_has_three_steps_after_the_ones_it_needs(dataset):
    s = with_arms(dataset)
    sample = Sample(s.dataset.samples[0], s, "out")
    names = [st.name for st in sample.steps()]
    assert names.index("flucut_only-priming") < names.index("references")
    assert names.index("irma_only-priming") < names.index("references")
    assert names[-1] == "consensus_only-priming"
    assert "consensus_only-priming" in step_names(s)


def test_the_commands_of_an_arm(dataset):
    s = with_arms(dataset)
    sample = Sample(s.dataset.samples[0], s, "out")
    steps = {st.name: st for st in sample.steps()}
    flucut = steps["flucut_only-priming"]
    assert f"{OPTIONS} -j 8 -o out/runA/barcode01/arms/only-priming/flucut" \
        in flucut.command
    assert steps["irma_only-priming"].output == \
        "out/runA/barcode01/arms/only-priming/irma"
    consensus = steps["consensus_only-priming"].command
    assert "only-priming=out/runA/barcode01/irma/runA_barcode01_IRMA," \
        "out/runA/barcode01/arms/only-priming/irma" in consensus


def test_the_raw_reads_are_joined_for_the_flucut_run_of_an_arm(
        tmp_path, dataset, monkeypatch):
    monkeypatch.chdir(tmp_path)
    s = with_arms(dataset)
    sample = Sample(s.dataset.samples[0], s, "out")
    for step in sample.steps():
        if step.name != "raw_reads" and \
                not step.name.endswith("only-priming"):
            os.makedirs(os.path.dirname(step.output), exist_ok=True)
            with open(step.output, "w") as handle:
                handle.write('{"running": false}')
    names = [st.name for st in steps_to_do(sample)]
    assert names == ["raw_reads", "flucut_only-priming",
                     "irma_only-priming", "consensus_only-priming"]


def test_the_arms_of_paired_reads_take_both_files(tmp_path, dataset):
    (tmp_path / "samples.tsv").write_text(
        "sample\treads_source\treads_1\treads_2\tflucut_options\n"
        "SRR1\tfastq\treads/SRR1_1.fastq.gz\treads/SRR1_2.fastq.gz\t"
        "-p illumina\n")
    s = with_arms(dataset)
    sample = Sample(s.dataset.samples[0], s, "out")
    steps = {st.name: st for st in sample.steps()}
    flucut = steps["flucut_only-priming"].command
    assert f"-p illumina {OPTIONS} -j 8" in flucut
    assert flucut.endswith("out/SRR1/reads/SRR1_1.fastq.gz "
                           "out/SRR1/reads/SRR1_2.fastq.gz")
    irma = steps["irma_only-priming"].command
    assert "flucut/SRR1_1.fastq.gz flucut/SRR1_2.fastq.gz irma" in irma
    consensus = steps["consensus_only-priming"].command
    assert "--references out/SRR1/alignments/references.fasta" in consensus
    assert "--classifier" not in consensus
