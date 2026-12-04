from testing import UNI12, UNI13_RC, exact_alignment, random_seq
from amplicon_classifier.amplicons import build_units
from amplicon_classifier.unmapped import classify_unmapped
from amplicon_classifier.seqio import revcomp

FLANK = random_seq(30, 20)


def units_of(reference, params, alignments):
    return build_units(alignments, {reference.name: reference}, params)


def test_complete_amplicon(reference, params):
    read = FLANK + reference.seq + revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 600)
    (unit,), _, parts = units_of(reference, params, [aln])
    assert unit.category == "full" and not unit.reverse
    assert (unit.left.kind, unit.left.origin, unit.left.pos) == \
        ("12", "terminal", 12)
    assert (unit.right.kind, unit.right.origin, unit.right.pos) == \
        ("13", "terminal", 586)
    assert unit.template_len == 575 and parts == [unit]


def test_same_amplicon_read_on_the_minus_strand(reference, params):
    read = FLANK + reference.seq + revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 600, reverse=True)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "full" and unit.reverse
    assert unit.read_span == (43, 618)


def test_internally_primed_amplicon(reference, params):
    # the primer replaced the 12 bases before position 300
    read = FLANK + UNI12 + reference.seq[300:] + revcomp(FLANK)
    aln = exact_alignment(reference, read, 42, 300, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "internal_5p"
    assert (unit.left.origin, unit.left.pos) == ("internal", 300)
    assert unit.left.distance == 288


def test_fragment_without_primers(reference, params):
    read = reference.seq[200:400]
    aln = exact_alignment(reference, read, 0, 200, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "fragment" and unit.n_primers == 0
    assert unit.left.origin is None and unit.left.call == "no primer"


def test_internal_deletion_from_two_alignments(reference, params):
    read = FLANK + reference.seq[:150] + reference.seq[450:] + FLANK
    first = exact_alignment(reference, read, 30, 0, 150)
    second = exact_alignment(reference, read, 180, 450, 150)
    (unit,), _, _ = units_of(reference, params, [second, first])
    assert unit.category == "deletion"
    assert unit.deletions == [(150, 450)]
    assert unit.blocks == [(0, 150), (450, 600)]


def test_stretch_not_aligned_is_not_a_deletion(reference, params):
    # 120 bases of the read between the alignments, 120 of the reference
    read = reference.seq[:200] + random_seq(120, 21) + reference.seq[320:]
    first = exact_alignment(reference, read, 0, 0, 200)
    second = exact_alignment(reference, read, 320, 320, 280)
    (unit,), _, _ = units_of(reference, params, [first, second])
    assert unit.deletions == [] and unit.blocks == [(0, 600)]


def test_two_amplicons_joined_end_to_end(reference, params):
    amplicon = reference.seq
    read = FLANK + amplicon + amplicon + FLANK
    first = exact_alignment(reference, read, 30, 0, 600)
    second = exact_alignment(reference, read, 630, 0, 600)
    units, junctions, parts = units_of(reference, params, [first, second])
    assert len(units) == 2 and len(parts) == 2
    assert junctions == ["amplicons joined end to end"]


def test_amplicon_joined_to_one_which_does_not_map(reference, params):
    other = UNI12 + random_seq(200, 22) + UNI13_RC
    read = FLANK + reference.seq + other
    aln = exact_alignment(reference, read, 30, 0, 600)
    units, _, parts = units_of(reference, params, [aln])
    assert len(units) == 1 and parts == [units[0], None]


def test_reads_which_do_not_map(reference, params):
    template = random_seq(150, 23)
    refs = [reference]

    def kind(read):
        found = classify_unmapped(read, params, refs)
        return found.kind, found.category

    assert kind(UNI12 + UNI13_RC) == ("dimer", "unplaced_fragment")
    found = classify_unmapped(FLANK + UNI12 + template + UNI13_RC, params,
                              refs)
    assert found.kind == "offtarget" and found.template == template
    assert found.category == "unplaced_fragment"
    assert kind(UNI12 + template) == ("one_primer", "unplaced_fragment")
    assert kind(template) == ("no_primer", "unplaced_fragment")


def test_read_not_mapped_of_the_length_of_a_segment(reference, params):
    # the template of the reference is 575 bases: within 80 of it
    template = random_seq(540, 24)
    found = classify_unmapped(FLANK + UNI12 + template + UNI13_RC, params,
                              [reference])
    assert (found.kind, found.category) == ("offtarget", "unplaced_amplicon")


def test_flanks_of_a_deletion_which_overlap_in_the_read(reference, params):
    # 40 bases of the read fit both flanks
    read = reference.seq[:200] + reference.seq[400:]
    first = exact_alignment(reference, read, 0, 0, 200)
    second = exact_alignment(reference, read, 200, 400, 200)
    second.qs, second.rs = 160, 360          # as if aligned 40 bases back
    second.bq, second.br, second.bl = [160], [360], [240]
    (unit,), _, _ = units_of(reference, params, [first, second])
    assert unit.category == "deletion"
    # the 40 bases are counted once, with the second flank
    assert unit.blocks == [(0, 160), (360, 600)]
    assert unit.deletions == [(160, 360)]


def test_deletion_with_a_flank_too_short_to_map(reference, params):
    # the primer, 20 bases of the start of the segment, then its end
    read = FLANK + reference.seq[:32] + reference.seq[400:] + FLANK
    aln = exact_alignment(reference, read, 62, 400, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "deletion"
    assert (unit.left.kind, unit.left.origin, unit.left.pos) == \
        ("12", "terminal", 12)
    assert unit.blocks == [(12, 32), (400, 600)]
    assert unit.deletions == [(32, 400)]
    assert unit.template_len == 207


def test_same_at_the_end_of_the_segment(reference, params):
    read = FLANK + reference.seq[:200] + reference.seq[568:] + FLANK
    aln = exact_alignment(reference, read, 30, 0, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "deletion"
    assert (unit.right.kind, unit.right.origin, unit.right.pos) == \
        ("13", "terminal", 586)
    assert unit.blocks == [(0, 200), (568, 587)]
    assert unit.deletions == [(200, 568)]


def test_flank_of_fewer_bases_than_flucut_reads_stays_internal(
        reference, params):
    # 6 bases of the segment end after the primer: fewer than
    # junction_flank_bases, so the end is internal, as in flucut
    few = params.rules.junction_flank_bases - 2
    read = FLANK + reference.seq[:12 + few] + reference.seq[400:] + FLANK
    aln = exact_alignment(reference, read, 42 + few, 400, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.left.kind, unit.left.origin) == ("12", "internal")
    assert unit.category == "internal_5p"


def test_flank_with_errors_at_flucuts_limit(reference, params):
    # one difference in 8 bases of the flank, two in 9 to 16, three in
    # 17 to 24
    for size, changed, terminal in ((8, [3], True), (8, [2, 4, 6], False),
                                    (10, [3, 6], True),
                                    (10, [2, 5, 8], False),
                                    (18, [3, 9, 15], True)):
        flank = list(reference.seq[12:12 + size])
        for i in changed:
            flank[i] = "A" if flank[i] != "A" else "C"
        read = FLANK + UNI12 + "".join(flank) + reference.seq[400:] + FLANK
        aln = exact_alignment(reference, read, 42 + size, 400, 200)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert (unit.category == "deletion") == terminal
        assert (unit.left.origin == "terminal") == terminal


def test_flank_which_is_also_the_site_stays_internal(params):
    # at a site of internal priming whose next bases are those of the
    # segment end, the flank is the site itself: the end is internal
    from amplicon_classifier.references import Reference
    start = random_seq(20, 60)
    body = start + random_seq(380, 61) + UNI12 + start + \
        random_seq(200, 62)
    seq = UNI12 + body + UNI13_RC
    ref = Reference("ref", "segment 4", seq, 4, 12, 13)
    read = FLANK + seq[412:] + FLANK
    aln = exact_alignment(ref, read, 42, 424, 200)
    (unit,), _, _ = build_units([aln], {"ref": ref}, params)
    assert (unit.left.kind, unit.left.origin) == ("12", "internal")
    assert unit.category == "internal_5p"


def test_read_collinear_into_the_flank_stays_internal(params):
    # an internal site whose bases are those of the terminus but for the
    # first 7: the aligner aligns the 13 bases which fit the site; the
    # flank fits the terminus better than the site, but the read runs on
    # from the rest along the reference into it, leaving fewer than
    # junction_flank_bases: internal
    from amplicon_classifier.references import Reference
    template = random_seq(20, 66)
    other = "".join("A" if b != "A" else "C" for b in template[:7])
    body = template + random_seq(360, 67) + other + template[7:] + \
        random_seq(200, 68)
    seq = UNI12 + body + UNI13_RC
    ref = Reference("ref", "segment 4", seq, 4, 12, 13)
    read = FLANK + UNI12 + template + seq[412:612] + FLANK
    aln = exact_alignment(ref, read, 49, 399, 213)
    (unit,), _, _ = build_units([aln], {"ref": ref}, params)
    assert (unit.left.kind, unit.left.origin) == ("12", "internal")
    assert unit.category == "internal_5p"


def test_deletion_with_a_flank_shorter_than_the_clipped_bases(reference,
                                                               params):
    # 9 bases of the end of the segment after the junction: too few to
    # align, and few enough to pass for bases clipped before a primer
    read = FLANK + reference.seq[:200] + reference.seq[578:] + FLANK
    aln = exact_alignment(reference, read, 30, 0, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "deletion"
    assert (unit.right.kind, unit.right.origin, unit.right.pos) == \
        ("13", "terminal", 586)
    assert unit.blocks == [(0, 200), (578, 587)]
    assert unit.deletions == [(200, 578)]


def test_same_at_the_start_of_the_segment(reference, params):
    read = FLANK + reference.seq[:21] + reference.seq[400:] + FLANK
    aln = exact_alignment(reference, read, 51, 400, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "deletion"
    assert (unit.left.kind, unit.left.origin, unit.left.pos) == \
        ("12", "terminal", 12)
    assert unit.deletions == [(21, 400)]


def test_bases_clipped_before_an_internal_primer_stay_internal(reference,
                                                               params):
    read = FLANK + reference.seq[:300] + random_seq(7, 41) + UNI13_RC + \
        FLANK
    aln = exact_alignment(reference, read, 30, 0, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "internal_3p"
    assert (unit.right.kind, unit.right.origin) == ("13", "internal")


def test_one_template_aligned_in_two_overlapping_pieces(reference, params):
    """The aligner may align the end of a template again as a second
    alignment which re-uses read bases of the first: the overlap is the
    same on the reference and in the read, and the two are one
    template."""
    read = FLANK + reference.seq + revcomp(FLANK)
    first = exact_alignment(reference, read, 30, 0, 450)
    second = exact_alignment(reference, read, 30 + 410, 410, 190)
    (unit,), junctions, _ = units_of(reference, params, [first, second])
    assert unit.category == "full" and junctions == []
    assert (unit.left.pos, unit.right.pos) == (12, 586)
    assert unit.deletions == [] and unit.blocks == [(0, 600)]


def test_a_stretch_read_twice_is_not_joined(reference, params):
    """A read which carries a stretch of the segment twice: the two
    alignments overlap on the reference but not in the read, and stay
    apart."""
    seq = reference.seq
    read = FLANK + seq[:450] + seq[410:] + revcomp(FLANK)
    first = exact_alignment(reference, read, 30, 0, 450)
    second = exact_alignment(reference, read, 480, 410, 190)
    units, junctions, _ = units_of(reference, params, [first, second])
    assert len(units) == 2
    assert junctions == ["same segment, rearranged"]


def test_uni12_primer_at_the_3_prime_end(reference, params):
    # a Uni12-side primer annealed inside, on the other strand: flucut's ff
    read = FLANK + reference.seq[:300] + revcomp(UNI12) + FLANK
    aln = exact_alignment(reference, read, 30, 0, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.right.kind, unit.right.flucut_primer) == ("12", "ff")
    assert unit.right.call == "internal" and unit.category == "internal_3p"


def test_uni13_primer_at_the_5_prime_end_is_not_flucuts(reference, params):
    read = FLANK + revcomp(UNI13_RC) + reference.seq[300:] + revcomp(FLANK)
    aln = exact_alignment(reference, read, 43, 300, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.left.kind == "13" and unit.left.flucut_primer is None
    assert unit.left.call == "no primer" and unit.category == "fragment"


def test_terminal_window_counts_from_the_terminus(reference, params):
    window = params.rules.terminal_window
    # primed at the last distance of the window, and just beyond it
    for at, origin in ((12 + window, "terminal"),
                       (12 + window + 1, "internal")):
        read = FLANK + UNI12 + reference.seq[at:] + revcomp(FLANK)
        aln = exact_alignment(reference, read, 42, at, 600 - at)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.origin == origin


def test_genome_like_a_primer_is_not_taken_for_one(params):
    # the read runs on, unaligned, through a stretch of the genome which
    # resembles the primer: with the bases outside it, the match
    # continues the reference, and is genome; followed by other bases
    # (an adapter), the same match is a primer
    from amplicon_classifier.references import Reference
    body = random_seq(300, 50) + revcomp(UNI12) + random_seq(300, 51)
    seq = UNI12 + body + UNI13_RC
    ref = Reference("ref", "segment 4", seq, 4, 12, 13)
    beyond = params.rules.genome_min_outside + 2
    for after, primer in ((seq[324:324 + beyond], False),
                          (random_seq(beyond, 53), True)):
        read = FLANK + seq[:324] + after
        aln = exact_alignment(ref, read, 30, 0, 312)
        (unit,), _, _ = build_units([aln], {"ref": ref}, params)
        assert (unit.right.hit is not None) == primer
        assert unit.category == ("internal_3p" if primer else "full")


def test_match_closer_to_the_genome_than_to_the_primer(params):
    # the read ends in a stretch of the genome one base away from the
    # primer: whatever the bases outside it (none, or an adapter), it is
    # genome
    from amplicon_classifier.references import Reference
    site = revcomp(UNI12)
    site = site[:5] + ("A" if site[5] != "A" else "C") + site[6:]
    body = random_seq(300, 54) + site + random_seq(300, 55)
    seq = UNI12 + body + UNI13_RC
    ref = Reference("ref", "segment 4", seq, 4, 12, 13)
    for extra in (0, 20):
        read = FLANK + seq[:324] + random_seq(extra, 58)
        aln = exact_alignment(ref, read, 30, 0, 312)
        (unit,), _, _ = build_units([aln], {"ref": ref}, params)
        assert unit.right.hit is None and unit.category == "full"


def test_facing_primer_with_errors_followed_by_bases(params):
    # a Uni12 primer facing the 3' end with one error, at an internal
    # place where the genome differs from it at two bases: at the end of
    # the read it is a primer; with bases of the read after it, only a
    # whole primer without errors would be
    from amplicon_classifier.references import Reference

    def changed(s, at):
        return "".join(("A" if b != "A" else "C") if i in at else b
                       for i, b in enumerate(s))
    site = revcomp(UNI12)
    body = random_seq(300, 63) + changed(site, (2, 8)) + random_seq(300, 64)
    seq = UNI12 + body + UNI13_RC
    ref = Reference("ref", "segment 4", seq, 4, 12, 13)
    for extra, primer in ((0, True), (20, False)):
        read = FLANK + seq[:312] + changed(site, (2,)) + \
            random_seq(extra, 65)
        aln = exact_alignment(ref, read, 30, 0, 312)
        (unit,), _, _ = build_units([aln], {"ref": ref}, params)
        assert (unit.right.hit is not None) == primer


def test_few_primer_bases_at_the_read_edge_only_at_a_terminus(
        reference, params):
    # a primer overhanging the read, fewer than min_edge_bases inside it
    keep = params.rules.min_edge_bases - 2
    for at, primer in ((12, True), (300, False)):
        read = UNI12[-keep:] + reference.seq[at:] + revcomp(FLANK)
        aln = exact_alignment(reference, read, keep, at, 600 - at)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert (unit.left.hit is not None) == primer


def test_primer_whose_template_is_not_aligned(reference, params):
    # the primer, then 40 bases which do not align, then the alignment
    read = FLANK + UNI12 + random_seq(40, 52) + reference.seq[300:] + \
        revcomp(FLANK)
    aln = exact_alignment(reference, read, 82, 300, 300)
    (unit,), _, parts = units_of(reference, params, [aln])
    assert unit.left.kind == "12" and unit.left.origin == "not_located"
    assert unit.category == "fragment" and parts == [unit]
