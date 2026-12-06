"""Alignments kept in a directory of their own, so that the reads can be
classified again (with other rules) without mapping them anew.

The directory holds:

- `alignments.bam` (with samtools; else `alignments.sam.gz`): the
  records of minimap2 in its own order, the records of each read
  together, as the classification reads them;
- `alignments.json`: how they were made: minimap2's version and options,
  the reads (path, size and a hash of their first and last megabyte),
  the references (path and MD5);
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

from .mapping import MINIMAP2_OPTIONS, mapping_command, minimap2_running

EDGE_BYTES = 1 << 20     # the reads are hashed by their first and last bytes
BAM = "alignments.bam"
SAM = "alignments.sam.gz"
RECORD = "alignments.json"
REFERENCES = "references.fasta"


def minimap2_version(minimap2: str) -> str:
    """The version minimap2 reports."""
    done = subprocess.run([minimap2, "--version"], capture_output=True,
                          text=True, check=True)
    return done.stdout.strip()


def _edges_hash(path: str) -> str:
    """The MD5 of the first and the last EDGE_BYTES of a file: tells a
    replaced file from the same one without reading it whole."""
    size = os.path.getsize(path)
    with open(path, "rb") as handle:
        digest = hashlib.md5(handle.read(EDGE_BYTES))
        if size > EDGE_BYTES:
            handle.seek(max(EDGE_BYTES, size - EDGE_BYTES))
            digest.update(handle.read())
    return digest.hexdigest()


def reads_identity(reads: list[str]) -> list[dict]:
    """The reads files by absolute path, size and hash of their edges."""
    return [{"path": os.path.abspath(r), "bytes": os.path.getsize(r),
             "edges_md5": _edges_hash(r)} for r in reads]


def _same_reads(kept: list[dict], now: list[dict]) -> bool:
    """Whether the reads of a record are those given: every field the
    record holds is the same (a record without the hash of the edges
    matches on path and size only)."""
    return len(kept) == len(now) and all(
        all(now_one.get(key) == value for key, value in one.items())
        for one, now_one in zip(kept, now))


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
               ("minimap2_version", "minimap2_options")) and \
        _same_reads(record.get("reads", []), now["reads"]) and \
        record.get("references", {}).get("md5") == now["references"]["md5"]


def complete_record(directory: str, reads: list[str]) -> None:
    """Add the hash of the edges of the reads to a record made without
    it, for the alignments that `reusable()` has accepted (a directory
    which cannot be written is left as it is)."""
    with open(os.path.join(directory, RECORD)) as handle:
        record = json.load(handle)
    if all("edges_md5" in one for one in record["reads"]):
        return
    record["reads"] = reads_identity(reads)
    try:
        _write_record(directory, record)
    except OSError:
        pass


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
    try:
        _map_into(mapping_command(minimap2, kept, reads, threads), tmp, bam)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    os.replace(tmp, path)
    other = os.path.join(directory, SAM if bam else BAM)
    if os.path.exists(other):
        os.remove(other)
    _write_record(directory, mapping_record(minimap2, reads, references))


def _map_into(mapping: list[str], tmp: str, bam: bool) -> None:
    """Run the `mapping` command and write its records to the file `tmp`
    (BAM with samtools, else compressed SAM)."""
    command = ["samtools", "view", "-b", "-@", "2", "-o", tmp, "-"] if bam \
        else ["gzip", "-c", "-3"]
    with minimap2_running(mapping) as mapper:
        with open(os.devnull if bam else tmp, "wb") as raw:
            writer = subprocess.run(command, stdin=mapper.stdout,
                                    stdout=raw)
    if writer.returncode != 0:
        raise RuntimeError(f"{command[0]} failed writing {tmp}")


@contextmanager
def open_alignments(directory: str) -> Iterator[IO[str]]:
    """The kept records of minimap2, as SAM text."""
    path = _alignments_file(directory)
    if path is None:
        raise FileNotFoundError(f"no {BAM} or {SAM} in {directory}")
    if path.endswith(".bam"):
        reader = subprocess.Popen(["samtools", "view", "-h", path],
                                  stdout=subprocess.PIPE, text=True,
                                  bufsize=1 << 20)
        try:
            yield reader.stdout
        except BaseException:
            reader.kill()
            reader.wait()
            reader.stdout.close()
            raise
        reader.stdout.close()
        if reader.wait() != 0:
            raise RuntimeError(f"could not read {path}")
    else:
        with gzip.open(path, "rt") as handle:
            yield handle
