"""Finished IRMA runs left in IRMA's working directory.

IRMA works in <tmpdir>/<user>/IRMAv<version>/<name>-<random> (tmpdir:
the pipeline setting irma_tmpdir, /dev/shm by default) and moves that
folder to its output path only at its end. If the move fails (e.g. the
output folder was removed meanwhile), the finished run stays in
<tmpdir>. Such a run can be moved into place instead of running IRMA
again.
"""

import glob
import getpass
import os
import shutil
import time

MIN_AGE_SECONDS = 120    # a folder changed more recently may be in use


def _in_use(folder: str) -> bool:
    """Whether a process (of this user) has its working directory or an
    open file inside <folder>."""
    folder = os.path.realpath(folder) + os.sep
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            links = [os.readlink(f"/proc/{pid}/cwd")]
            fd_dir = f"/proc/{pid}/fd"
            links += [os.readlink(os.path.join(fd_dir, fd))
                      for fd in os.listdir(fd_dir)]
        except OSError:
            continue
        if any((link + os.sep).startswith(folder) for link in links):
            return True
    return False


def _finished(folder: str) -> bool:
    """Whether an IRMA folder holds a finished run: its amended
    consensus sequences are written."""
    return any(os.path.getsize(f) > 0 for f in
               glob.glob(os.path.join(folder, "amended_consensus", "*.fa")))


def finished_runs(output: str, tmpdir: str) -> list[str]:
    """The finished, unused IRMA folders in <tmpdir> for the IRMA output
    path <output>, the most recent first."""
    pattern = os.path.join(tmpdir, getpass.getuser(), "IRMA*",
                           f"{os.path.basename(output)}-*")
    now = time.time()
    found = [f for f in glob.glob(pattern) if os.path.isdir(f) and
             now - os.path.getmtime(f) > MIN_AGE_SECONDS and _finished(f)
             and not _in_use(f)]
    return sorted(found, key=os.path.getmtime, reverse=True)


def recover(output: str, tmpdir: str) -> str:
    """Move the most recent finished IRMA run for <output> into place;
    return the folder it came from, or "" if there is none."""
    if os.path.exists(output):
        return ""
    runs = finished_runs(output, tmpdir)
    if not runs:
        return ""
    os.makedirs(os.path.dirname(output), exist_ok=True)
    shutil.move(runs[0], output)
    return runs[0]
