"""The record of the flucut build that ran."""

import json
import os
import subprocess

from sample_runner import flucut_build
from sample_runner.dataset import Dataset
from sample_runner.settings import load_settings
from sample_runner.steps import Sample


def git(repo, *args):
    subprocess.run(["git", "-C", str(repo), "-c", "user.name=t",
                    "-c", "user.email=t@t", *args], check=True,
                   capture_output=True)


def small_repository(tmp_path):
    """A repository with a source file and a built program."""
    repo = tmp_path / "repo"
    (repo / "src").mkdir(parents=True)
    (repo / "bin").mkdir()
    (repo / "src" / "a.c").write_text("int a;\n")
    git(repo, "init", "-q")
    git(repo, "add", "src/a.c")
    git(repo, "commit", "-q", "-m", "x")
    program = repo / "bin" / "flucut"
    program.write_text("#!/bin/sh\necho flucut 9\n")
    program.chmod(0o755)
    return repo, program


def default_dataset(dataset):
    text = open(dataset).read().replace("  flucut: bin/flucut\n", "")
    with open(dataset, "w") as handle:
        handle.write(text)
    return Dataset(dataset)


def test_default_build_names_the_commit(dataset, tmp_path, monkeypatch):
    repo, program = small_repository(tmp_path)
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(repo))
    ds = default_dataset(dataset)
    os.utime(repo / "src" / "a.c", (1, 1))
    record = flucut_build.describe_build(str(program), ds)
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    assert record["commit"] == commit and record["dirty"] is False
    assert record["build"] == f"flucut-{commit[:7]}"
    assert record["version"] == "flucut 9" and len(record["sha256"]) == 16


def test_a_file_among_the_build_inputs_is_checked(dataset, tmp_path,
                                                  monkeypatch):
    repo, program = small_repository(tmp_path)
    (repo / "Makefile").write_text("all:\n")
    git(repo, "add", "Makefile")
    git(repo, "commit", "-q", "-m", "y")
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(repo))
    ds = default_dataset(dataset)
    os.utime(repo / "src" / "a.c", (1, 1))
    os.utime(repo / "Makefile", (1, 1))
    assert flucut_build.describe_build(str(program), ds)["dirty"] is False
    os.utime(repo / "Makefile", None)
    os.utime(program, (1, 1))
    assert flucut_build.describe_build(str(program), ds)["dirty"] is True


def test_changed_sources_make_the_build_dirty(dataset, tmp_path,
                                              monkeypatch):
    repo, program = small_repository(tmp_path)
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(repo))
    ds = default_dataset(dataset)
    (repo / "src" / "a.c").write_text("int b;\n")
    record = flucut_build.describe_build(str(program), ds)
    assert record["dirty"] is True and record["build"].endswith("-dirty")


def test_a_named_program_is_named_by_its_path(dataset, tmp_path):
    program = tmp_path / "tools" / "flucut-b66d99e" / "bin" / "flucut"
    program.parent.mkdir(parents=True)
    program.write_text("#!/bin/sh\necho flucut 1\n")
    program.chmod(0o755)
    text = open(dataset).read().replace(
        "flucut: bin/flucut", f"flucut: {program}")
    with open(dataset, "w") as handle:
        handle.write(text)
    record = flucut_build.describe_build(str(program), Dataset(dataset))
    assert record["build"] == "flucut-b66d99e" and "commit" not in record


def test_the_flucut_step_writes_the_record(dataset):
    s = load_settings(dataset)
    first = Sample(s.dataset.samples[0], s, "out")
    command = first.steps()[1].command
    assert "flucut_build.json" in command
    assert command.index("flucut_build.json") < command.index("bin/flucut ")
    text = command.split("printf '%s\\n' ")[1].split(" > ")[0]
    assert json.loads(subprocess.run(
        ["bash", "-c", f"printf '%s' {text}"], capture_output=True,
        text=True).stdout)["program"].endswith("bin/flucut")
