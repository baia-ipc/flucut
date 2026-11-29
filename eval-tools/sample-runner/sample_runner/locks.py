"""Locks that let runners on several machines share the samples.

A sample is locked by a file <output-dir>/locks/<sample>.lock holding
"<host> <pid> <kind>":
  - kind "runner": a runner (sample-runner run) is processing the
    sample; other runners leave the sample to it;
  - kind "step": a step started outside a runner is still running (e.g.
    the step of a runner that was stopped); runners wait for it to end,
    then continue the sample.
A lock whose process no longer exists is stale and is taken over.
"""

import glob
import os
import socket
import subprocess
import threading
import time

HOST = socket.gethostname()

FREE, BUSY, WAIT = "free", "busy", "wait"
CHECK_SECONDS = 2


def lock_path(results: str, sid: str) -> str:
    return os.path.join(results, "locks", f"{sid}.lock")


def _lock_files(results: str) -> list[str]:
    return glob.glob(os.path.join(results, "locks", "**", "*.lock"),
                     recursive=True)


def _alive(host: str, pid: int) -> bool:
    """Whether process <pid> exists on <host>."""
    if host == HOST:
        try:
            os.kill(pid, 0)
            return True
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
    try:
        code = subprocess.run(
            ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", host,
             f"ps -p {pid}"], capture_output=True, timeout=30).returncode
    except subprocess.TimeoutExpired:
        return True    # host not reachable: assume the process is alive
    return code == 0 or code == 255    # 255: ssh failed, assume alive


def _read(path: str) -> tuple[str, int, str] | None:
    try:
        with open(path) as handle:
            host, pid, kind = handle.read().split()
        return host, int(pid), kind
    except (OSError, ValueError):
        return None


def write_lock(results: str, sid: str, host: str, pid: int, kind: str
               ) -> bool:
    """Create the lock of <sid>; False if it exists already."""
    path = lock_path(results, sid)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o664)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w") as handle:
        handle.write(f"{host} {pid} {kind}\n")
    return True


def _take_over(path: str, stale: tuple | None) -> None:
    """Remove the stale lock <path> (content <stale>), unless another
    runner has replaced it meanwhile: the lock is first renamed to a
    name of this runner, which only one runner can do."""
    private = f"{path}.{HOST}.{os.getpid()}.{threading.get_ident()}"
    try:
        os.rename(path, private)
    except FileNotFoundError:
        return    # another runner took it over
    if _read(private) != stale:    # a fresh lock: put it back
        try:
            os.link(private, path)
        except FileExistsError:
            pass
    os.remove(private)


def _mine(results: str, sid: str) -> bool:
    held = _read(lock_path(results, sid))
    return bool(held) and held[0] == HOST and held[1] == os.getpid()


def claim(results: str, sid: str) -> str:
    """Try to lock <sid> for this runner: FREE (locked now), BUSY (another
    runner has it) or WAIT (a step of it is still running)."""
    for _ in range(2):
        if write_lock(results, sid, HOST, os.getpid(), "runner"):
            # (checked again: another runner taking over a stale lock at
            # the same time could have replaced it)
            time.sleep(CHECK_SECONDS)
            return FREE if _mine(results, sid) else BUSY
        held = _read(lock_path(results, sid))
        if held and _alive(held[0], held[1]):
            return BUSY if held[2] == "runner" else WAIT
        _take_over(lock_path(results, sid), held)
    return BUSY


def live_locks(results: str) -> set:
    """The samples whose lock is held by a running process, on any
    machine (one ssh per other machine)."""
    held = {}
    for path in _lock_files(results):
        lock = _read(path)
        if lock:
            sid = os.path.relpath(path, os.path.join(results, "locks"))
            held[sid[:-len(".lock")]] = lock
    pids = {}
    for host in {h for h, _, _ in held.values()}:
        cmd = ["ps", "-e", "-o", "pid="]
        if host != HOST:
            cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10",
                   host] + cmd
        try:
            out = subprocess.run(cmd, capture_output=True, text=True,
                                 timeout=30).stdout
            pids[host] = {int(p) for p in out.split()}
        except subprocess.TimeoutExpired:
            pids[host] = None    # unknown: assume alive
    return {sid for sid, (host, pid, _) in held.items()
            if pids[host] is None or pid in pids[host]}


def local_steps(results: str) -> int:
    """Steps of this machine still running outside a runner (locks of
    kind "step" whose process is alive here)."""
    n = 0
    for path in _lock_files(results):
        held = _read(path)
        if held and held[0] == HOST and held[2] == "step" and \
                _alive(HOST, held[1]):
            n += 1
    return n


def release(results: str, sid: str) -> None:
    held = _read(lock_path(results, sid))
    if held and held[0] == HOST and held[1] == os.getpid():
        os.remove(lock_path(results, sid))
