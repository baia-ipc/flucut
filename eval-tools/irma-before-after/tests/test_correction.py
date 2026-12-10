"""The consensus corrected by read class, on a small IRMA run: DI flanks
cut at one junction and 5' terminal reads which disagree at one column."""

import json
import os

import pysam
import pytest

from irma_before_after import correct
from testing import random_seq

LENGTH, COLUMN = 300, 50     # the column (0-based) where the classes differ


def _irma_run(path, consensus, reads):
    """An IRMA run of segment 4: its consensus, amended consensus and BAM
    of `reads` ((name, start, sequence), aligned without gaps)."""
    os.makedirs(path / "amended_consensus")
    (path / "A_HA_H5.fasta").write_text(f">A_HA_H5\n{consensus}\n")
    (path / "amended_consensus" / "s_4.fa").write_text(f">s_4\n{consensus}\n")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "A_HA_H5", "LN": LENGTH}]}
    unsorted = str(path / "unsorted.bam")
    with pysam.AlignmentFile(unsorted, "wb", header=header) as bam:
        for name, start, seq in reads:
            read = pysam.AlignedSegment(bam.header)
            read.query_name, read.query_sequence = name, seq
            read.reference_id, read.reference_start = 0, start
            read.cigartuples = [(0, len(seq))]
            read.mapping_quality = 60
            read.query_qualities = pysam.qualitystring_to_array(
                "I" * len(seq))
            bam.write(read)
    pysam.sort("-o", str(path / "A_HA_H5.bam"), unsorted)
    pysam.index(str(path / "A_HA_H5.bam"))
    os.remove(unsorted)


class _Classes:
    """Read classes by name, as correct.ReadClasses gives them."""

    def __init__(self, names):
        self.names = names

    def on(self, gene):
        return lambda name: "di" if "_j" in name else \
            self.names.get(name, "rest")


def _run(tmp_path, n_di, n_full, min_full=30):
    truth = random_seq(LENGTH, 7)
    di_base = "ACGT"[("ACGT".index(truth[COLUMN]) + 1) % 4]
    di = truth[:COLUMN] + di_base + truth[COLUMN + 1:]
    # the DI reads outvote the 5' terminal reads: the consensus has their base
    consensus = di if n_di > n_full else truth
    reads, names = [], {}
    for k in range(n_di):
        reads += [(f"d{k}_j1", 0, di[:150]), (f"d{k}_j2", 200, di[200:])]
    for k in range(n_full):
        reads.append((f"f{k}", 0, truth))
        names[f"f{k}"] = "full"
    run = tmp_path / "s_IRMA"
    _irma_run(run, consensus, reads)
    config = correct.Config(classifier="", outdir=str(tmp_path),
                            irma=str(run), min_full=min_full)
    os.makedirs(tmp_path / "out" / "amended_consensus")
    found = correct._segment(str(run), 4, _Classes(names), None, config,
                             "s_corrected", str(tmp_path / "out"))
    segment, rows = found
    seq = (tmp_path / "out" / "amended_consensus" / "s_corrected_4.fa") \
        .read_text().split("\n")[1]
    return segment, rows, seq, truth, consensus


def test_without_deletion_reads_nothing_changes(tmp_path):
    segment, rows, seq, truth, consensus = _run(tmp_path, 0, 40)
    assert rows == [] and segment["changed"] == segment["flagged"] == 0
    assert seq == consensus == truth
    assert segment["region_end_left"] == ""      # no junction


def test_too_few_full_templates_flags_and_changes_nothing(tmp_path):
    segment, rows, seq, truth, consensus = _run(tmp_path, 40, 5)
    assert segment["changed"] == 0 and seq == consensus
    # every column the two classes call differently is flagged: here one
    assert [r["column"] for r in rows] == [COLUMN + 1]
    assert rows[0]["decision"] == "flagged: DI reads only"
    assert rows[0]["full_depth"] == 5 and "< 30" in rows[0]["reason"]


def test_enough_full_templates_change_the_column(tmp_path):
    segment, rows, seq, truth, consensus = _run(tmp_path, 40, 35)
    assert segment["changed"] == 1 and seq == truth != consensus
    row = rows[0]
    assert row["consensus"] == consensus[COLUMN]
    assert row["corrected"] == truth[COLUMN]
    assert row["full_depth"] == 35 and row["di_depth"] == 40
    assert row["alleles_full"].count(":35") == 1


def test_the_floor_is_an_option(tmp_path):
    segment, _, seq, truth, _ = _run(tmp_path, 40, 25, min_full=20)
    assert segment["changed"] == 1 and seq == truth


@pytest.mark.parametrize("dry_run", [False, True])
def test_whole_run_and_dry_run(tmp_path, dry_run):
    """The command on a classifier output: the corrected run is written
    beside, the IRMA run is not changed; a dry run writes the tables
    only."""
    import gzip
    from amplicon_classifier.table import HEADER
    truth = random_seq(LENGTH, 7)
    run = tmp_path / "s_IRMA"
    _irma_run(run, truth, [(f"f{k}", 0, truth) for k in range(3)])
    before = (run / "A_HA_H5.fasta").read_text()
    classifier = tmp_path / "classifier"
    classifier.mkdir()
    (classifier / "references.fasta").write_text(">r x segment 4\nACGT\n")
    (classifier / "classifier_summary.json").write_text(json.dumps({
        "sample": "s", "settings": {"min_deletion": 80},
        "references": [{"name": "r", "adapted_bases": 0}]}))
    row = ("f{k}\t1\t1\t300\tr\t+\t13\tUni12\t0\tterminal\t0\t288\tUni13"
           "\t0\tterminal\t0\t276\t.\tterminal_5p\t.\t0.99\t13\t288\t1\n")
    with gzip.open(classifier / "reads.tsv.gz", "wt") as handle:
        handle.write(HEADER + "".join(row.format(k=k) for k in range(3)))
    result = correct.run(correct.Config(
        classifier=str(classifier), outdir=str(tmp_path / "out"),
        irma=str(run), dry_run=dry_run))
    out = tmp_path / "out" / "s_IRMA_corrected"
    assert result["changed"] == 0 and result["settings"]["min_full"] == 30
    assert result["reads_not_classified"] == 0
    assert (out / "corrections.tsv").exists()
    assert (out / "A_HA_H5.fasta").exists() != dry_run
    assert (run / "A_HA_H5.fasta").read_text() == before
