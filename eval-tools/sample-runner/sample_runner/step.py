"""One step of a sample: its command, its log, its output and when it is
done (see steps.py for the steps and what finished means for each)."""

import json
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass

from sample_runner.settings import PACKAGE

COMMAND = os.path.join(os.path.dirname(PACKAGE), "sample-runner")
PYTHON = f"{shlex.quote(sys.executable)} -W ignore"
TIME = "/usr/bin/time -v"
q = shlex.quote    # every path in a command is quoted: it runs in a shell


def environment() -> dict:
    """The environment of a step: that of the runner, with the programs
    of the runner's own Python environment (minimap2, samtools) found last
    on the PATH, so that a runner started over ssh finds them, and none of
    them hides a program of the machine."""
    env = dict(os.environ)
    bindir = os.path.dirname(sys.executable)
    env["PATH"] = os.pathsep.join(p for p in (env.get("PATH", ""), bindir)
                                  if p)
    return env


@dataclass
class Step:
    name: str
    command: str
    log: str
    output: str
    finished: object    # function: whether the output is finished
    recover: object = None  # function: output taken from elsewhere, or ""
    before: object = None   # function run just before the command: "" or
    after: object = None    # after it: a message, which fails the step

    def done(self) -> bool:
        return self.finished(self.output)

    def _hook(self, hook, handle) -> bool:
        """Run <hook>; False (its message written to the log) if it
        reports a problem."""
        try:
            message = hook() if hook else ""
        except OSError as error:
            message = str(error)
        if message:
            handle.write(f"{self.name}: {message}\n")
        return not message

    def run(self) -> bool:
        os.makedirs(os.path.dirname(self.log), exist_ok=True)
        with open(self.log, "w") as handle:
            if not self._hook(self.before, handle):
                return False
            handle.flush()
            code = subprocess.run(self.command, shell=True,
                                  executable="/bin/bash", stdout=handle,
                                  stderr=subprocess.STDOUT,
                                  env=environment()).returncode
            if not self._hook(self.after, handle):
                return False
        return code == 0 and self.done()


def exists(path: str) -> bool:
    return os.path.exists(path)


def flucut_finished(path: str) -> bool:
    try:
        with open(path) as handle:
            return json.load(handle).get("running") is False
    except (OSError, ValueError):
        return False
