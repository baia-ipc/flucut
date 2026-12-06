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


def test_the_flucut_step_writes_the_record_when_it_runs(dataset, tmp_path):
    s = load_settings(dataset)
    first = Sample(s.dataset.samples[0], s, str(tmp_path / "out"))
    step = first.steps()[1]
    assert "flucut_build.json" not in step.command
    assert step.before() == ""
    record = json.load(open(f"{first.flucut_dir}/flucut_build.json"))
    assert record["program"].endswith("bin/flucut")


def test_the_record_follows_a_rebuild_between_samples(dataset, tmp_path):
    program = tmp_path / "bin" / "flucut"
    program.parent.mkdir()
    program.write_text("#!/bin/sh\necho flucut 1\n")
    program.chmod(0o755)
    s = load_settings(dataset)
    out = str(tmp_path / "out")
    one, two = (Sample(r, s, out) for r in s.dataset.samples)
    one.steps()[1].before()
    program.write_text("#!/bin/sh\necho flucut 2\n")
    two.steps()[1].before()
    first = json.load(open(f"{one.flucut_dir}/flucut_build.json"))
    second = json.load(open(f"{two.flucut_dir}/flucut_build.json"))
    assert first["sha256"] != second["sha256"]
    assert second["version"] == "flucut 2"


def test_a_program_rebuilt_while_flucut_runs_fails_the_step(dataset,
                                                            tmp_path):
    program = tmp_path / "bin" / "flucut"
    program.parent.mkdir()
    program.write_text("#!/bin/sh\necho flucut 1\n")
    program.chmod(0o755)
    s = load_settings(dataset)
    sample = Sample(s.dataset.samples[0], s, str(tmp_path / "out"))
    step = sample.steps()[1]
    step.command = f"echo '#!/bin/sh' > {program}"    # a rebuild
    assert step.run() is False
    assert "changed while flucut ran" in open(step.log).read()
    assert s.check_flucut(sample.flucut_dir) != ""


def test_an_unchanged_program_passes_the_check(dataset, tmp_path):
    program = tmp_path / "bin" / "flucut"
    program.parent.mkdir()
    program.write_text("#!/bin/sh\necho flucut 1\n")
    s = load_settings(dataset)
    s.record_flucut(str(tmp_path / "d"))
    assert s.check_flucut(str(tmp_path / "d")) == ""


def test_a_broken_link_among_the_sources_is_skipped(tmp_path, monkeypatch):
    repo, _ = small_repository(tmp_path)
    os.symlink(repo / "nowhere", repo / "src" / "broken.c")
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(repo))
    assert flucut_build._newest(("src",)) == \
        os.path.getmtime(repo / "src" / "a.c")


def test_without_git_the_build_is_unknown_and_dirty(dataset, tmp_path,
                                                    monkeypatch):
    not_a_repository = tmp_path / "plain"
    (not_a_repository / "src").mkdir(parents=True)
    program = not_a_repository / "flucut"
    program.write_text("#!/bin/sh\necho flucut 1\n")
    program.chmod(0o755)
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(not_a_repository))
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path))
    record = flucut_build.describe_build(str(program),
                                         default_dataset(dataset))
    assert record["build"] == "flucut-unknown-dirty"
    assert record["dirty"] is True and record["commit"] == ""
