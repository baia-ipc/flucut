"""The same sample-runner command on several machines (--on).

`run` starts a runner in the background on each host; the other commands
(stop) run in the foreground on each host and show their output. Every
host is tried, also after one has failed; the hosts that failed are
reported at the end.
"""

import os
import shlex
import subprocess
import sys


def without_on(argv: list[str]) -> list[str]:
    """The arguments without --on and its value."""
    words = list(argv)
    if "--on" in words:
        i = words.index("--on")
        del words[i:i + 2]
        return words
    return [w for w in words if not w.startswith("--on=")]


def remote_command(words: list[str], script: str, background: bool) -> str:
    """What a host executes: the command <words> in the current directory.
    "cd d && c &" would background the whole list in a subshell that
    keeps ssh's streams open, so ssh would never return; only the runner
    goes to the background, its streams redirected."""
    command = shlex.join([sys.executable, script] + words)
    remote = f"cd {shlex.quote(os.getcwd())} || exit 1; "
    if background:
        return remote + (f"setsid nohup {command} > /dev/null 2>&1 "
                         f"< /dev/null &")
    return remote + command


def on_hosts(hosts: str, argv: list[str], script: str,
             dry_run: bool = False) -> list[str]:
    """Run the command <argv> (without --on) on each of <hosts>; returns
    the hosts on which ssh failed. <dry_run> with `run`: only print what
    each host would run, start nothing (stop shows by itself what it
    would do, with its own --dry-run)."""
    words = without_on(argv)
    background = words[0] == "run"
    failed = []
    for host in hosts.split(","):
        remote = remote_command(words, script, background)
        if dry_run and background:
            print(f"{host}: would run: {remote}")
            continue
        code = subprocess.run(
            ["ssh", "-n", "-o", "BatchMode=yes", host, remote]).returncode
        if code != 0:
            print(f"{host}: ssh failed (exit {code})", file=sys.stderr)
            failed.append(host)
        elif background:
            print(f"runner started on {host}")
    return failed
