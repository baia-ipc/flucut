"""Alignments kept in a directory of their own, so that the reads can be
classified again (with other rules) without mapping them anew.

The directory holds:

- `alignments.bam` (with samtools; else `alignments.sam.gz`): the
  records of minimap2 in its own order, the records of each read
  together, as the classification reads them;
- `alignments.json`: how they were made: minimap2's version and options,
  the reads (path and size), the references (path and MD5);
- `references.fasta`: the references the reads were mapped to (a copy,
  unless the references given are that file already).

The alignments are used only if they are those a new mapping would make
(reusable()); then the per-read table is the same as that of a run which
maps the reads. Every file is written under a name unique to the process
and the machine and renamed when complete, and the record last, so that
several machines can share the directory and a half-written file is
never taken for alignments.
"""

import gzip
import hashlib
import json
import os
import shutil
import socket
import subprocess
from contextlib import contextmanager
from typing import IO, Iterator

from .mapping import MINIMAP2_OPTIONS, start_minimap2

BAM = "alignments.bam"
SAM = "alignments.sam.gz"
RECORD = "alignments.json"
REFERENCES = "references.fasta"


def minimap2_version(minimap2: str) -> str:
    """The version minimap2 reports."""
    done = subprocess.run([minimap2, "--version"], capture_output=True,
                          text=True, check=True)
    return done.stdout.strip()


def reads_identity(reads: list[str]) -> list[dict]:
    """The reads files by absolute path and size."""
    return [{"path": os.path.abspath(r), "bytes": os.path.getsize(r)}
            for r in reads]


def _md5(path: str) -> str:
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def _temporary(path: str) -> str:
    """A name to write `path` under until it is complete, unique to this
    process on this machine."""
    return f"{path}.{socket.gethostname()}.{os.getpid()}.tmp"


def mapping_record(minimap2: str, reads: list[str], references: str
                   ) -> dict:
    """What tells whether kept alignments are still those a mapping
    would make."""
    return {"minimap2_version": minimap2_version(minimap2),
            "minimap2_options": list(MINIMAP2_OPTIONS),
            "reads": reads_identity(reads),
            "references": {"path": os.path.abspath(references),
                           "md5": _md5(references)}}


def _write_record(directory: str, record: dict) -> None:
    path = os.path.join(directory, RECORD)
    tmp = _temporary(path)
    with open(tmp, "w") as handle:
        json.dump(record, handle, indent=1)
    os.replace(tmp, path)


def _alignments_file(directory: str) -> str | None:
    for name in (BAM, SAM):
        if os.path.exists(os.path.join(directory, name)):
            return os.path.join(directory, name)
    return None


def reusable(directory: str, minimap2: str, reads: list[str],
             references: str) -> bool:
    """Whether the alignments kept in `directory` are those a new mapping
    would make: same minimap2 version and options, same reads (by path
    and size), same references (by content)."""
    record_path = os.path.join(directory, RECORD)
    if _alignments_file(directory) is None or \
            not os.path.exists(record_path):
        return False
    with open(record_path) as handle:
        record = json.load(handle)
    now = mapping_record(minimap2, reads, references)
    return all(record.get(key) == now[key] for key in
               ("minimap2_version", "minimap2_options", "reads")) and \
        record.get("references", {}).get("md5") == now["references"]["md5"]


def make_alignments(minimap2: str, references: str, reads: list[str],
                    directory: str, threads: int) -> None:
    """Map the reads to the references (a FASTA file) and keep the
    alignments in `directory`: the references, the BAM (with samtools;
    else compressed SAM), then the record."""
    os.makedirs(directory, exist_ok=True)
    record_path = os.path.join(directory, RECORD)
    if os.path.exists(record_path):
        os.remove(record_path)
    kept = os.path.join(directory, REFERENCES)
    if os.path.realpath(kept) != os.path.realpath(references):
        tmp = _temporary(kept)
        shutil.copyfile(references, tmp)
        os.replace(tmp, kept)
    bam = shutil.which("samtools") is not None
    path = os.path.join(directory, BAM if bam else SAM)
    tmp = _temporary(path)
    mapper = start_minimap2(minimap2, kept, reads, threads)
    command = ["samtools", "view", "-b", "-@", "2", "-o", tmp, "-"] if bam \
        else ["gzip", "-c", "-3"]
    with open(os.devnull if bam else tmp, "wb") as raw:
        writer = subprocess.run(command, stdin=mapper.stdout, stdout=raw)
    mapper.stdout.close()
    if mapper.wait() != 0 or writer.returncode != 0:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise RuntimeError(f"could not map the reads to {path}")
    os.replace(tmp, path)
    other = os.path.join(directory, SAM if bam else BAM)
    if os.path.exists(other):
        os.remove(other)
    _write_record(directory, mapping_record(minimap2, reads, references))


@contextmanager
def open_alignments(directory: str) -> Iterator[IO[str]]:
    """The kept records of minimap2, as SAM text."""
    path = _alignments_file(directory)
    if path.endswith(".bam"):
        reader = subprocess.Popen(["samtools", "view", "-h", path],
                                  stdout=subprocess.PIPE, text=True,
                                  bufsize=1 << 20)
        try:
            yield reader.stdout
        finally:
            reader.stdout.close()
            if reader.wait() != 0:
                raise RuntimeError(f"could not read {path}")
    else:
        with gzip.open(path, "rt") as handle:
            yield handle
