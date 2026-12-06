"""Kept alignments: a classification from them gives the table of a run
which maps the reads; they are reused only while still valid; the
choice of the references writes its record beside them."""

import gzip
import json
import os
import shutil
import subprocess
import sys

import pytest

import amplicon_classifier.kept_alignments as kept
from testing import UNI12, UNI13_RC, random_seq
from amplicon_classifier.pipeline import Config, run
from amplicon_classifier.reference_choice import (choose_and_write,
                                                  record_path)

SIMULATE = os.path.join(os.path.dirname(__file__), "..", "..",
                        "read-simulation", "read-simulation")
needs_tools = pytest.mark.skipif(
    shutil.which("minimap2") is None or shutil.which("samtools") is None,
    reason="minimap2 or samtools not in the PATH")


@pytest.fixture
def sample(tmp_path):
    genome = tmp_path / "genome.fasta"
    with open(genome, "w") as out:
        for segment, length in ((1, 2300), (4, 1750)):
            seq = UNI12 + random_seq(length - 25, segment) + UNI13_RC
            out.write(f">seg{segment} test virus segment {segment}\n"
                      f"{seq}\n")
    sim = tmp_path / "sim"
    subprocess.run([sys.executable, "-I", SIMULATE, "simulate", str(genome),
                    str(sim), "--reads-per-segment", "150",
                    "--internal-share", "0.4", "--seed", "4",
                    "--error-rate", "0.02"], check=True)
    return str(genome), str(sim / "reads.fastq.gz")


def _table(directory):
    with gzip.open(os.path.join(directory, "reads.tsv.gz"), "rt") as h:
        return h.read()


@needs_tools
def test_classification_from_kept_alignments_is_that_of_a_mapping(
        tmp_path, sample, monkeypatch):
    genome, reads = sample
    aln = str(tmp_path / "alignments")

    def config(out, **more):
        return Config(reads=[reads], outdir=str(tmp_path / out),
                      name="sim", references=genome, threads=2, **more)
    run(config("fresh"))
    assert run(config("", alignments=aln, only_align=True)) is None
    assert sorted(os.listdir(aln)) == ["alignments.bam", "alignments.json",
                                       "references.fasta"]
    # kept alignments are read, not made again
    monkeypatch.setattr("amplicon_classifier.pipeline.make_alignments",
                        lambda *a: pytest.fail("mapped again"))
    run(config("kept", alignments=aln))
    assert _table(tmp_path / "kept") == _table(tmp_path / "fresh")


@needs_tools
def test_kept_alignments_are_made_again_when_out_of_date(tmp_path, sample):
    genome, reads = sample
    aln = str(tmp_path / "alignments")
    kept.make_alignments("minimap2", genome, [reads], aln, 2)
    assert kept.reusable(aln, "minimap2", [reads], genome)
    record = os.path.join(aln, kept.RECORD)
    with open(record) as h:
        made = json.load(h)
    made["minimap2_options"] = made["minimap2_options"] + ["-k", "15"]
    with open(record, "w") as h:
        json.dump(made, h)
    assert not kept.reusable(aln, "minimap2", [reads], genome)
    os.remove(record)       # alignments without a record are incomplete
    assert not kept.reusable(aln, "minimap2", [reads], genome)


@needs_tools
def test_choice_of_references_writes_its_record(tmp_path, sample):
    genome, reads = sample
    out = str(tmp_path / "chosen" / "references.fasta")
    record = choose_and_write(genome, [reads], out, False, "minimap2", 2)
    assert os.path.exists(out) and os.path.exists(record_path(out))
    assert [r["name"] for r in record["references"]] == ["seg1", "seg4"]
    assert not record["adapted"] and \
        all(r["adapted_bases"] == 0 for r in record["references"])


@pytest.fixture
def kept_directory(tmp_path):
    """Kept alignments (the files are dummies) made for a reads file and
    references; minimap2 is a script which gives its version."""
    minimap2 = tmp_path / "minimap2"
    minimap2.write_text("#!/bin/sh\necho 2.28\n")
    minimap2.chmod(0o755)
    genome = tmp_path / "genome.fasta"
    genome.write_text(">seg\nACGT\n")
    reads = tmp_path / "reads.fastq"
    reads.write_text("@r\nACGTACGT\n+\nIIIIIIII\n" * 100000)
    directory = tmp_path / "kept"
    directory.mkdir()
    (directory / kept.SAM).write_text("dummy")
    record = kept.mapping_record(str(minimap2), [str(reads)], str(genome))
    kept._write_record(str(directory), record)
    return str(minimap2), str(genome), str(reads), str(directory)


def test_replaced_reads_of_the_same_size_are_not_reused(kept_directory):
    minimap2, genome, reads, directory = kept_directory
    assert kept.reusable(directory, minimap2, [reads], genome)
    with open(reads, "rb") as handle:
        text = handle.read()
    # a change at the start, and one at the end, of a file of equal size
    for changed in (b"@x" + text[2:], text[:-2] + b"X\n"):
        with open(reads, "wb") as handle:
            handle.write(changed)
        assert len(changed) == len(text)
        assert not kept.reusable(directory, minimap2, [reads], genome)
        with open(reads, "wb") as handle:
            handle.write(text)
        assert kept.reusable(directory, minimap2, [reads], genome)


def test_alignments_made_without_the_hash_of_the_reads_are_reused(
        kept_directory):
    minimap2, genome, reads, directory = kept_directory
    record_path = os.path.join(directory, kept.RECORD)
    with open(record_path) as handle:
        record = json.load(handle)
    for one in record["reads"]:
        del one["edges_md5"]
    with open(record_path, "w") as handle:
        json.dump(record, handle)
    # matched on path and size; the hash is added for the next run
    assert kept.reusable(directory, minimap2, [reads], genome)
    kept.complete_record(directory, [reads])
    with open(record_path) as handle:
        assert "edges_md5" in json.load(handle)["reads"][0]
    assert kept.reusable(directory, minimap2, [reads], genome)
    with open(reads, "ab") as handle:       # a different size
        handle.write(b"@r\nA\n+\nI\n")
    assert not kept.reusable(directory, minimap2, [reads], genome)
