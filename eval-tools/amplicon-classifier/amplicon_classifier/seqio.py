"""Reading of FASTA files (Biopython) and of FASTQ files (streamed, for
the millions of reads of a sample)."""

import gzip
import subprocess
from typing import IO, Iterator

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Seq import reverse_complement as revcomp
from Bio.SeqRecord import SeqRecord

__all__ = ["revcomp", "open_text", "read_fasta", "write_fasta",
           "fastq_lines", "fastq_records", "read_name"]


def open_text(path: str) -> IO[str]:
    """Open a text file for reading, gzipped or not."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_fasta(path: str) -> list[tuple[str, str, str]]:
    """The records of a FASTA file: (name, description, sequence), the
    description without the name, the sequence in upper case."""
    with open_text(path) as handle:
        return [(title.partition(" ")[0], title.partition(" ")[2],
                 seq.upper())
                for title, seq in SeqIO.FastaIO.SimpleFastaParser(handle)]


def write_fasta(path: str, records: list[tuple[str, str]]) -> None:
    """Write (title, sequence) records to a FASTA file, each sequence on
    one line."""
    SeqIO.write((SeqRecord(Seq(seq), id=title, description="")
                 for title, seq in records), path, "fasta-2line")


def fastq_lines(path: str) -> tuple[IO[str], subprocess.Popen | None]:
    """The lines of a FASTQ file, decompressed by gzip if needed.

    Returns the file to read (iterate over it) and the gzip process
    (None for a plain file); the caller closes the file and waits for
    the process after reading.
    """
    if str(path).endswith(".gz"):
        proc = subprocess.Popen(["gzip", "-cd", str(path)],
                                stdout=subprocess.PIPE, text=True)
        return proc.stdout, proc
    return open(path), None


def fastq_records(path: str) -> Iterator[tuple[str, str]]:
    """The (title, sequence) pairs of a FASTQ file; the title is the
    header line without its leading '@'."""
    lines, proc = fastq_lines(path)
    try:
        for i, line in enumerate(lines):
            if i % 4 == 0:
                title = line[1:].rstrip("\n")
            elif i % 4 == 1:
                yield title, line.rstrip("\n")
    finally:
        lines.close()
        if proc is not None:
            proc.wait()


def read_name(title: str) -> str:
    """The name of a read: the first word of its title."""
    for i, char in enumerate(title):
        if char in " \t":
            return title[:i]
    return title
