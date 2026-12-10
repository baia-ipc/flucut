from collections import Counter

from amplicon_classifier.offtarget import cluster_offtarget
from amplicon_classifier.summary import (_clusters, _footprint,
                                         _short_parts, _split_impossible,
                                         cluster_sites)

from testing import UNI12, random_seq


def test_positions_grouped_into_sites():
    sites = cluster_sites({100: 3, 102: 10, 107: 1, 113: 4})
    assert [(s["position"], s["from"], s["to"], s["reads"])
            for s in sites] == [(102, 100, 107, 14), (113, 113, 113, 4)]


def test_template_under_the_primer(reference):
    seq = reference.seq
    # left end at 1-based position 301: the 12 bases before it
    template, mismatches = _footprint(reference, "left", 301,
                                      "AGCRAAAGCAGG")
    assert template == seq[288:300]
    # the terminus itself has no mismatch with the primer
    assert _footprint(reference, "left", 13, "AGCRAAAGCAGG") == (UNI12, 0)
    assert _footprint(reference, "right", 587, "AGTAGAAACAAGG")[1] == 0


def test_sites_where_the_primer_cannot_anneal_are_not_listed():
    sites = [{"mismatches": m, "reads": 10 * (m + 2)}
             for m in (-1, 2, 5, 6, 9)]
    # at the threshold the site is listed, one mismatch past it it is not
    kept, unlisted = _split_impossible(sites, 5)
    assert [s["mismatches"] for s in kept] == [-1, 2, 5]
    assert unlisted == {"max_mismatches": 5, "sites": 2, "reads": 80 + 110}
    # every site on request, and none counted as left out
    kept, unlisted = _split_impossible(sites, None)
    assert len(kept) == 5 and unlisted["sites"] == 0


def test_offtarget_groups():
    one, two = random_seq(200, 50), random_seq(150, 51)
    samples = [(one[:24], 200, True, one)] * 8 + \
        [(two[:24], 150, True, two)] * 2
    clusters = cluster_offtarget(samples)
    assert [c["sampled_reads"] for c in clusters] == [8, 2]
    assert clusters[0]["representative"] == one
    assert clusters[0]["template_length"] == 200


def test_every_cluster_with_enough_reads_is_listed():
    counts = Counter({("deletion", "r", 100, 900): 500,
                      ("deletion", "r", 120, 900): 19,
                      ("deletion", "r", 300, 700): 20,
                      ("deletion", "s", 50, 1500): 700})
    got = _clusters(counts, "deletion", ("reference", "from", "to"), 20)
    assert [(c["reference"], c["from"], c["reads"]) for c in got] == [
        ("s", 50, 700), ("r", 100, 500), ("r", 300, 20)]


def test_short_parts_counted_by_reference():
    class Ref:
        name = "r"
    counts = Counter({("short_part_units", "r"): 3, ("short_part", "r"): 4,
                      ("short_part_between", "r"): 1,
                      ("short_part_bases", "r"): 380,
                      ("short_part_at", "r", 250, 310): 4})
    got = _short_parts(counts, [Ref()], 150, 3)
    assert got["parts"] == 4 and got["bases"] == 380
    assert got["by_reference"]["r"]["amplicons"] == 3
    assert got["between_deletions"] == 1
    assert got["clusters"] == [
        {"reference": "r", "from": 250, "to": 310, "reads": 4}]
