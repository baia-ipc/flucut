"""The programs the classifier runs (minimap2, samtools, gzip): their
failures are reported with what they wrote, and no process or file is
left open. Fake programs stand for them."""

import io
import os
import stat
import subprocess

import pytest

import amplicon_classifier.kept_alignments as kept
import amplicon_classifier.seqio as seqio
from testing import UNI12, UNI13_RC, make_params, make_reference, random_seq
from amplicon_classifier.mapping import minimap2_running
from amplicon_classifier.pipeline import Config, _analyse, run
from amplicon_classifier.reference_choice import (_adapt_once,
                                                  write_read_sample)


def program(directory, name, body):
    """An executable shell script `name` in `directory`."""
    path = os.path.join(directory, name)
    with open(path, "w") as handle:
        handle.write("#!/bin/sh\n" + body + "\n")
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)
    return path


@pytest.fixture
def failing_minimap2(tmp_path):
    return program(tmp_path, "minimap2",
                   'echo "[ERROR] no such index" >&2\nexit 3')


@pytest.fixture
def genome(tmp_path):
    path = tmp_path / "genome.fasta"
    seq = UNI12 + random_seq(1700, 4) + UNI13_RC
    path.write_text(f">seg4 test virus segment 4\n{seq}\n")
    return str(path)


@pytest.fixture
def reads(tmp_path):
    path = tmp_path / "reads.fastq"
    path.write_text("".join(f"@r{i}\n{random_seq(50, i)}\n+\n{'I' * 50}\n"
                            for i in range(20)))
    return str(path)


def test_failed_minimap2_is_reported_with_what_it_wrote(
        tmp_path, genome, reads, failing_minimap2):
    config = Config(reads=[reads], outdir=str(tmp_path / "out"), name="s",
                    references=genome, threads=1,
                    minimap2=failing_minimap2)
    with pytest.raises(RuntimeError, match="no such index"):
        run(config)


def test_failed_minimap2_when_keeping_alignments(tmp_path, genome, reads,
                                                 failing_minimap2):
    directory = str(tmp_path / "kept")
    with pytest.raises(RuntimeError, match="no such index"):
        kept.make_alignments(failing_minimap2, genome, [reads], directory, 1)
    assert not [f for f in os.listdir(directory) if f.endswith(".tmp")]


def test_failed_minimap2_when_adapting_references(tmp_path, reads,
                                                  failing_minimap2):
    with pytest.raises(RuntimeError, match="no such index"):
        _adapt_once([make_reference()], reads, failing_minimap2, 1)


def test_minimap2_is_ended_when_the_code_using_it_raises():
    with pytest.raises(ValueError):
        with minimap2_running(["sleep", "60"]) as process:
            raise ValueError("the analysis failed")
    assert process.poll() is not None and process.stdout.closed


def test_gzip_failure_is_reported(tmp_path, monkeypatch):
    program(tmp_path, "gzip", "cat > /dev/null\nexit 1")
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    config = Config(reads=[], outdir=str(tmp_path), name="s", references="",
                    threads=1)
    with pytest.raises(RuntimeError, match="gzip failed"):
        _analyse(config, [], make_params(), io.StringIO(""),
                 str(tmp_path / "reads.tsv.gz"))


def test_no_kept_alignments_in_a_directory(tmp_path):
    with pytest.raises(FileNotFoundError, match="alignments"):
        with kept.open_alignments(str(tmp_path)):
            pass


def test_error_while_reading_kept_alignments_is_not_hidden(tmp_path,
                                                           monkeypatch):
    # samtools fails; the error of the code reading is the one raised
    program(tmp_path, "samtools", "exit 1")
    (tmp_path / kept.BAM).write_text("not a bam file")
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    with pytest.raises(ValueError, match="own error"):
        with kept.open_alignments(str(tmp_path)):
            raise ValueError("own error")
    with pytest.raises(RuntimeError, match="could not read"):
        with kept.open_alignments(str(tmp_path)):
            pass


def test_fastq_sample_stopped_early_closes_what_it_opened(tmp_path,
                                                          monkeypatch):
    path = tmp_path / "reads.fastq.gz"
    text = "".join(f"@r{i}\n{random_seq(50, i)}\n+\n{'I' * 50}\n"
                   for i in range(5000))
    subprocess.run(["gzip", "-c"], input=text.encode(), check=True,
                   stdout=open(path, "wb"))
    started = []
    popen = subprocess.Popen

    def recording_popen(*args, **kwargs):
        started.append(popen(*args, **kwargs))
        return started[-1]
    monkeypatch.setattr(seqio.subprocess, "Popen", recording_popen)
    assert write_read_sample([str(path)], str(tmp_path / "s.fasta"), 3) == 3
    assert started and all(p.poll() is not None and p.stdout.closed
                           for p in started)
