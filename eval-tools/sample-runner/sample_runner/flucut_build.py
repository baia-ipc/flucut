"""Which flucut runs, and a record of which build it was.

A dataset file may name the program (`tools: flucut:`, a pinned build to
reproduce a run). Without it, the flucut built from this repository runs:
`bin/flucut` of the repository holding sample-runner.

Each sample's flucut step writes `flucut_build.json` beside flucut's
summary, so that the output says which build made it. The record is made
for each sample just before flucut starts (a program rebuilt during a
run is recorded as it is then), and the step fails if the program
changed while flucut ran:

  build      flucut-<commit>, with -dirty added when the sources differ
             from the commit or are newer than the program (the program
             may then not be the build of that commit); flucut-unknown
             (dirty) when git does not give the commit; for a named
             program, the part of its path called flucut-<commit>, else
             its path
  program    the program that ran
  commit     the commit of this repository, empty if git does not give
             it (default program only)
  dirty      true when the build inputs differ from that commit, or are
             newer than the program (default program only)
  sha256     the first 16 hex digits of the checksum of the program
  version    what `flucut --version` prints
"""

import hashlib
import json
import os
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


def _git(*args: str) -> str | None:
    """The output of a git command in this repository; None if it fails."""
    try:
        done = subprocess.run(["git", "-C", REPOSITORY, *args],
                              capture_output=True, text=True)
    except OSError:
        return None
    return done.stdout.strip() if done.returncode == 0 else None


def _mtime(path: str) -> float:
    """Modification time of a file; 0 for a broken symbolic link or a
    file that has gone."""
    try:
        return os.path.getmtime(path)
    except OSError:
        return 0.0


def _newest(paths: tuple) -> float:
    newest = 0.0
    for name in paths:
        top = os.path.join(REPOSITORY, name)
        if os.path.isfile(top):
            newest = max(newest, _mtime(top))
            continue
        for here, _, files in os.walk(top):
            for f in files:
                newest = max(newest, _mtime(os.path.join(here, f)))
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
    newer = _mtime(program) < _newest(BUILD_INPUTS) \
        if os.path.isfile(program) else False
    dirty = commit is None or changed is None or bool(changed) or newer
    record.update(commit=commit or "", dirty=dirty)
    record["build"] = f"flucut-{commit[:7] if commit else 'unknown'}" \
        + ("-dirty" if dirty else "")
    return record


RECORD_NAME = "flucut_build.json"


def write_record(program: str, ds: Dataset, directory: str) -> str:
    """Write the record of <program>, as it is now, to <directory>."""
    record = describe_build(program, ds)
    os.makedirs(directory, exist_ok=True)
    with open(os.path.join(directory, RECORD_NAME), "w") as handle:
        json.dump(record, handle, indent=1)
        handle.write("\n")
    return ""


def check_record(program: str, directory: str) -> str:
    """A message if <program> is not the one recorded in <directory>
    (rebuilt while flucut ran), else an empty string."""
    with open(os.path.join(directory, RECORD_NAME)) as handle:
        recorded = json.load(handle).get("sha256", "")
    now = _sha256(program) if os.path.isfile(program) else ""
    if now == recorded:
        return ""
    return (f"{program} changed while flucut ran (checksum {recorded} "
            f"recorded, {now} now): the record does not describe this run")
