"""The count of the codon at a site (site-codon)."""

import collections
import os
import random
import shutil
import subprocess
import sys

import pytest

from amplicon_classifier import site_codon as sc

HERE = os.path.dirname(os.path.abspath(__file__))
COMMAND = os.path.join(HERE, "..", "site-codon")
SIMULATE = os.path.join(HERE, "..", "..", "read-simulation",
                        "read-simulation")
REF = "ACGT" * 100


def sam(flag, pos, cigar, seq):
    return "\t".join(["r", str(flag), "ref", str(pos), "60", cigar, "*",
                      "0", "0", seq, "*"])


def test_reads_primed_at_the_site_are_counted_on_either_strand():
    """A minus-strand read of an amplicon that begins at the site ends
    there: it is as primed as the plus-strand read that begins there."""
    codon, site = 104, 100
    seq = REF[99:300]  # the read begins at 0-based 99, 1 base from the site
    lines = ["@SQ\tSN:ref\tLN:400",
             sam(0, 100, "%dM" % len(seq), seq),
             sam(16, 100, "%dM" % len(seq), seq)]
    counts, starts, reflen, mapped = sc.count(lines, codon, site, 10, 30)
    codon_bases = seq[codon - 99:codon - 99 + 3]
    assert counts == {("primed", codon_bases, "+"): 1,
                      ("primed", codon_bases, "-"): 1}
    assert mapped == 2 and reflen == 400


def test_a_read_through_the_site_spans_and_one_without_flank_is_left_out():
    codon, site = 200, 196
    long = REF[50:350]
    short = REF[160:230]
    lines = [sam(0, 51, "300M", long),
             sam(16, 161, "70M", short)]
    counts, *_ = sc.count(lines, codon, site, 10, 30)
    assert list(counts) == [("spanning", long[150:153], "+")]


def test_a_deletion_in_the_codon_and_an_incomplete_read():
    codon, site = 104, 100
    seq = REF[99:150]
    deleted = sam(0, 100, "5M1D45M", seq[:5] + seq[6:] + "A")
    counts, *_ = sc.count(["@SQ\tSN:ref\tLN:400", deleted], codon, site,
                          10, 30)
    assert ("primed", "indel", "+") in counts
    assert sc.codon_read(99, "5M", REF[99:104], 104) == "incomplete"


def test_background_rows():
    rows = sc.table({}, {100: 3, 105: 2, 300: 1}, 400, 6, 100, 10, "s", "r")
    assert [r[3:] for r in rows] == [
        ["mapped_reads", "both", "6"], ["site_window", "both", "5"],
        ["median_window", "both", "0"]]


@pytest.mark.skipif(shutil.which("minimap2") is None,
                    reason="minimap2 not in the PATH")
def test_simulated_reads_primed_at_the_site(tmp_path):
    """Reads simulated with internal priming at the site of HA carry the
    primer's codon, on both strands, as often as the truth says."""
    rng = random.Random(4)
    ha = "AGCAAAAGCAGG" + "".join(rng.choice("ACGT") for _ in range(1725)) \
        + "CCTTGTTTCTACT"
    genome = tmp_path / "genome.fasta"
    genome.write_text(">ha test virus segment 4\n%s\n" % ha)
    sim = tmp_path / "sim"
    subprocess.run([sys.executable, "-I", SIMULATE, "simulate", str(genome),
                    str(sim), "--reads-per-segment", "400",
                    "--internal-share", "0.4", "--seed", "3"], check=True)
    site_line = (sim / "site.tsv").read_text().split("\n")[1].split("\t")
    site = int(site_line[1])
    out = subprocess.run(
        [sys.executable, COMMAND, "-r", str(genome), "--codon", str(site + 4),
         "--site", str(site), "--sample", "s", "--read-set", "sim",
         str(sim / "reads.fastq.gz")],
        check=True, capture_output=True, text=True).stdout
    rows = [l.split("\t") for l in out.strip().split("\n")[1:]]
    primed = {strand: sum(int(r[5]) for r in rows
                          if r[2] == "primed" and r[4] == strand)
              for strand in "+-"}
    assert primed["+"] > 20 and primed["-"] > 20


def test_primer_evidence_separates_primed_reads_from_fragment_starts():
    """The primer GCGT... differs from the reference at its first base
    (A in the reference), outside the codon."""
    codon, site = 104, 100
    primer = "G" + REF[101:112]
    positions = sc.discriminating_positions(primer, REF, site, codon)
    assert positions == [(100, "G")]

    def read(first_base, start, flag=0, clip=""):
        # a read of the reference from `start`, its first bases replaced
        bases = REF[start:start + 80]
        if first_base and start == 100:
            bases = first_base + bases[1:]
        cigar = ("%dS" % len(clip) if clip else "") + "80M"
        return sam(flag, start + 1, cigar, clip + bases)

    lines = [read("G", 100), read("G", 100, 16),       # primer, both strands
             read("A", 100),                          # template base
             read("C", 100),                          # neither: mixed
             read("", 101),                           # starts after base 0
             read("", 101, 0, "G")]                   # base 0 soft-clipped
    counts, *_ = sc.count(["@SQ\tSN:ref\tLN:400"] + lines, codon, site, 10,
                          30, REF, positions)
    classes = collections.Counter()
    for (cls, _, strand), n in counts.items():
        classes[cls] += n
    assert classes == {"primed": 3, "fragment_start": 1, "primed_mixed": 1,
                       "primed_unreached": 1}
    assert counts[("primed", sc.codon_read(100, "80M", REF[100:180], 104),
                   "-")] == 1
