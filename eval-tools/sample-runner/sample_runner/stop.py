"""Stop the runners of this machine without losing their work.

Each step they are running keeps running, and its sample is locked for
that step (locks.py, kind "step"), so that the next runners continue
the sample when the step ends. The sample-runner processes are stopped.
"""

import os
import re
import signal
import subprocess

from sample_runner.dataset import Dataset
from sample_runner.locks import HOST, lock_path


def processes() -> list[tuple[int, int, str]]:
    out = subprocess.run(["ps", "-u", str(os.getuid()), "-o",
                          "pid=,ppid=,args="], capture_output=True,
                         text=True).stdout
    rows = []
    for line in out.splitlines():
        pid, ppid, args = line.strip().split(None, 2)
        rows.append((int(pid), int(ppid), args))
    return rows


def is_runner(command: str) -> bool:
    """Whether a command line is that of a runner: sample-runner run
    (with or without the Python running it)."""
    words = command.split()
    return any(os.path.basename(w) == "sample-runner" and
               words[i + 1:i + 2] == ["run"] for i, w in enumerate(words))


def sample_of(command: str, samples: list[str]) -> str:
    """The sample a step command works on: the one whose directory
    (<sample>/) or file name (<sample> with _ for /) it names; the
    longest, if several match."""
    found = [s for s in samples
             if f"{s}/" in command or re.search(
                 re.escape(s.replace("/", "_")) + r"(?![0-9A-Za-z])",
                 command)]
    return max(found, key=len) if found else ""


def stop_runners(dataset: str, outdir: str, dry_run: bool) -> None:
    samples = [s["sample"] for s in Dataset(dataset).samples]
    procs = processes()
    runners = [p for p, _, a in procs if is_runner(a)]
    for runner in runners:
        for pid, ppid, cmd in procs:
            if ppid != runner:
                continue
            sid = sample_of(cmd, samples)
            if not sid:
                print(f"{HOST}: step {pid} of runner {runner}: sample not "
                      f"found in: {cmd[:120]}")
                continue
            print(f"{HOST}: {sid}: step {pid} keeps running, locked")
            if not dry_run:
                path = lock_path(outdir, sid)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, "w") as handle:
                    handle.write(f"{HOST} {pid} step\n")
    for pid in runners:
        print(f"{HOST}: stopping {pid}")
        if not dry_run:
            os.kill(pid, signal.SIGTERM)
