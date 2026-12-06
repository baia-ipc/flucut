"""Which flucut runs, and a record of which build it was.

A dataset file may name the program (`tools: flucut:`, a pinned build to
reproduce a run). Without it, the flucut built from this repository runs:
`bin/flucut` of the repository holding sample-runner.

Each sample's flucut step writes `flucut_build.json` beside flucut's
summary, so that the output says which build made it:

  build      flucut-<commit>, with -dirty added when the sources differ
             from the commit or are newer than the program (the program
             may then not be the build of that commit); for a named
             program, the part of its path called flucut-<commit>, else
             its path
  program    the program that ran
  commit     the commit of this repository (default program only)
  dirty      true when the build inputs differ from that commit, or are
             newer than the program (default program only)
  sha256     the first 16 hex digits of the checksum of the program
  version    what `flucut --version` prints
"""

import hashlib
import json
import os
import shlex
import subprocess

from sample_runner.dataset import Dataset, DatasetError

REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
BUILD_INPUTS = ("src", "ext", "metadata", "Makefile")


def named(ds: Dataset) -> bool:
    """True when the dataset file names the program (tools: flucut)."""
    return "flucut" in (ds.meta.get("tools") or {})


def program_of(ds: Dataset) -> str:
    """The flucut named by the dataset file, else the default one (the
    existence of which require_built checks)."""
    if named(ds):
        return ds.tool("flucut")
    return os.path.join(REPOSITORY, "bin", "flucut")


def require_built(program: str, ds: Dataset) -> None:
    """Stop with a message if the default program is not built."""
    if not named(ds) and not os.path.isfile(program):
        raise DatasetError(
            f"flucut is not built: run make in {REPOSITORY}, or name a "
            f"program under tools: flucut")


def _git(*args: str) -> str:
    done = subprocess.run(["git", "-C", REPOSITORY, *args],
                          capture_output=True, text=True)
    return done.stdout.strip() if done.returncode == 0 else ""


def _newest(paths: tuple) -> float:
    newest = 0.0
    for name in paths:
        top = os.path.join(REPOSITORY, name)
        if os.path.isfile(top):
            newest = max(newest, os.path.getmtime(top))
            continue
        for here, _, files in os.walk(top):
            for f in files:
                newest = max(newest, os.path.getmtime(os.path.join(here, f)))
    return newest


def _sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()[:16]


def _version(program: str) -> str:
    try:
        done = subprocess.run([program, "--version"], capture_output=True,
                              text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return ""
    return (done.stdout or done.stderr).strip()


def _named_build(program: str) -> str:
    parts = [p for p in program.split("/") if p.startswith("flucut-")]
    return parts[0] if parts else program


def describe_build(program: str, ds: Dataset) -> dict:
    """The record of <program>, as written to flucut_build.json."""
    record = {"program": program, "version": _version(program)}
    if os.path.isfile(program):
        record["sha256"] = _sha256(program)
    if named(ds):
        record["build"] = _named_build(program)
        return record
    commit = _git("rev-parse", "HEAD")
    changed = _git("status", "--porcelain", "--untracked-files=no", "--",
                   *BUILD_INPUTS)
    newer = os.path.getmtime(program) < _newest(BUILD_INPUTS) \
        if os.path.isfile(program) else False
    dirty = bool(changed) or newer
    record.update(commit=commit, dirty=dirty)
    record["build"] = f"flucut-{commit[:7]}" + ("-dirty" if dirty else "")
    return record


def record_command(record: dict, directory: str) -> str:
    """A shell command writing <record> to <directory>/flucut_build.json."""
    text = json.dumps(record, indent=1)
    return f"printf '%s\\n' {shlex.quote(text)} > " \
           f"{shlex.quote(directory)}/flucut_build.json"
