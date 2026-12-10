from dataclasses import replace

from testing import UNI12, UNI13_RC, exact_alignment, random_seq
from amplicon_classifier.amplicons import build_units
from amplicon_classifier.unmapped import classify_unmapped
from amplicon_classifier.seqio import revcomp
from amplicon_classifier.ends import CLIP_SLACK, MIN_PRIMER
from amplicon_classifier.flucut_classes import TERMINAL_WINDOW
from amplicon_classifier.primers import PRIMER_LEN, READ_END

FLANK = random_seq(30, 20)


def units_of(reference, params, alignments):
    return build_units(alignments, {reference.name: reference}, params)


def test_complete_amplicon(reference, params):
    read = FLANK + reference.seq + revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 600)
    (unit,), _, parts = units_of(reference, params, [aln])
    assert unit.category == "terminal_5p" and not unit.reverse
    assert (unit.left.kind, unit.left.origin, unit.left.pos) == \
        ("12", "terminal", 12)
    assert (unit.right.kind, unit.right.origin, unit.right.pos) == \
        ("13", "terminal", 586)
    assert unit.template_len == 575 and parts == [unit]


def test_same_amplicon_read_on_the_minus_strand(reference, params):
    read = FLANK + reference.seq + revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 600, reverse=True)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.category == "terminal_5p" and unit.reverse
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


def test_flank_the_aligner_leaves_is_terminal(reference, params):
    # the primer, 20 bases of the start of the segment (too few to map)
    # with 3 differences, then its end: the flank is the template beside
    # the terminus, and the amplicon lacks the bases between
    flank = list(reference.seq[12:32])
    for i in (3, 9, 15):
        flank[i] = "A" if flank[i] != "A" else "C"
    read = FLANK + reference.seq[:12] + "".join(flank) + \
        reference.seq[400:] + FLANK
    aln = exact_alignment(reference, read, 62, 400, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.left.kind, unit.left.origin, unit.left.pos) == \
        ("12", "terminal", 12)
    assert unit.category == "deletion"
    assert unit.deletions == [(32, 400)] and unit.blocks[0] == (12, 32)


def test_same_at_the_3_prime_end(reference, params):
    read = FLANK + reference.seq[:200] + reference.seq[560:] + FLANK
    aln = exact_alignment(reference, read, 30, 0, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.right.origin, unit.right.pos) == ("terminal", 586)
    assert unit.deletions == [(200, 560)] and unit.blocks[-1] == (560, 587)


def test_bases_clipped_between_primer_and_alignment(reference, params):
    # the aligner may leave a few template bases unaligned next to the
    # primer; they are template, and the end lies that many bases out
    for clipped, origin, pos in ((CLIP_SLACK, "internal", 300 - CLIP_SLACK),
                                 (CLIP_SLACK + 1, "undetermined", 300)):
        read = FLANK + UNI12 + random_seq(clipped, 7) + \
            reference.seq[300:] + revcomp(FLANK)
        aln = exact_alignment(reference, read, 42 + clipped, 300, 300)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.origin == origin
        assert unit.left.pos == pos


def test_clipped_bases_count_at_the_3_prime_end(reference, params):
    # 3 template bases unaligned before a Uni13 primer, 12 bases inside
    # the terminus: with them the end lies 9 bases inside, terminal
    read = FLANK + reference.seq[:575] + "TTT" + reference.seq[587:] + \
        revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 575)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.right.distance, unit.right.origin) == (9, "terminal")


def test_one_template_aligned_in_two_overlapping_pieces(reference, params):
    """The aligner may align the end of a template again as a second
    alignment which re-uses read bases of the first: the overlap is the
    same on the reference and in the read, and the two are one
    template."""
    read = FLANK + reference.seq + revcomp(FLANK)
    first = exact_alignment(reference, read, 30, 0, 450)
    second = exact_alignment(reference, read, 30 + 410, 410, 190)
    (unit,), junctions, _ = units_of(reference, params, [first, second])
    assert unit.category == "terminal_5p" and junctions == []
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


def with_site(reference, at, site):
    """The reference with `site` (forward strand) from `at` on: where a
    primer anneals beyond a 3' end at `at`."""
    seq = reference.seq[:at] + site + reference.seq[at + len(site):]
    return replace(reference, seq=seq)


def test_uni12_primer_at_the_3_prime_end(reference, params):
    # a Uni12-side primer annealed inside, on the other strand: flucut's ff;
    # the genome there matches the primer's 3' end only
    reference = with_site(reference, 300, revcomp(UNI12)[:4])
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
    # primed at the last distance of the window, and just beyond it
    for at, origin in ((12 + TERMINAL_WINDOW, "terminal"),
                       (12 + TERMINAL_WINDOW + 1, "internal")):
        read = FLANK + UNI12 + reference.seq[at:] + revcomp(FLANK)
        aln = exact_alignment(reference, read, 42, at, 600 - at)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.origin == origin


def test_aligned_terminus_cut_short_is_the_primer(reference, params):
    # the read begins with the last bases of the terminus, aligned; with
    # fewer than a cut primer keeps, a primer may have been trimmed
    for kept, call in ((MIN_PRIMER, "terminal"),
                       (MIN_PRIMER - 2, "undetermined")):
        read = reference.seq[12 - kept:]
        aln = exact_alignment(reference, read, 0, 12 - kept, len(read))
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.call == call


def test_few_bases_before_the_alignment_are_undetermined(reference, params):
    # fewer bases than a primer before an internal alignment, none of
    # them a primer: a primer cut short may be there
    for before, call in ((MIN_PRIMER, "undetermined"),
                         (MIN_PRIMER - 1, "no primer"),
                         (PRIMER_LEN - 2, "undetermined"),
                         (PRIMER_LEN - 1, "undetermined"),
                         (PRIMER_LEN, "no primer")):
        read = random_seq(before, 3) + reference.seq[300:]
        aln = exact_alignment(reference, read, before, 300, 300)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.call == call
        assert unit.category == ("undetermined" if call == "undetermined"
                                 else "fragment")


def test_end_beside_another_alignment_is_undetermined(reference, params):
    # two pieces of the segment in the wrong order, no primer between
    read = FLANK + UNI12 + reference.seq[400:500] + reference.seq[100:200] \
        + FLANK
    first = exact_alignment(reference, read, 42, 400, 100)
    second = exact_alignment(reference, read, 142, 100, 100)
    units, junctions, _ = units_of(reference, params, [first, second])
    assert junctions == ["same segment, rearranged"]
    assert units[0].right.call == "undetermined"
    assert units[1].left.call == "undetermined"


def test_primer_whose_template_is_not_aligned(reference, params):
    # the primer, then 40 bases which do not align, then the alignment
    read = FLANK + UNI12 + random_seq(40, 52) + reference.seq[300:] + \
        revcomp(FLANK)
    aln = exact_alignment(reference, read, 82, 300, 300)
    (unit,), _, parts = units_of(reference, params, [aln])
    assert unit.left.kind == "12" and unit.left.origin == "undetermined"
    assert unit.category == "undetermined" and parts == [unit]


def test_primer_like_stretch_inside_a_read_is_not_its_end(params):
    # a read running on through a primer-like stretch of genome: with
    # more than MAX_OUTER_ALIGNED aligned bases outside it, no primer
    from amplicon_classifier.ends import MAX_OUTER_ALIGNED
    from amplicon_classifier.references import Reference
    seq = UNI12 + random_seq(276, 4) + UNI12 + random_seq(287, 5) + UNI13_RC
    ref = Reference("ref", "test segment 4", seq, 4, 12, 13)
    for outer, call in ((MAX_OUTER_ALIGNED, "internal"),
                        (MAX_OUTER_ALIGNED + 1, "no primer")):
        read = seq[288 - outer:]
        aln = exact_alignment(ref, read, 0, 288 - outer, len(read))
        (unit,), _, _ = units_of(ref, params, [aln])
        assert unit.left.call == call


def test_3_prime_internal_end_needs_a_primer_like_site(reference, params):
    # a Uni13 primer after 300 aligned bases: internal where the genome
    # beyond resembles the primer (4 differences, as at a real site)
    for site, call in (("CCTGGGTTTTGCT", "internal"),
                       (reference.seq[300:313], "undetermined")):
        read = FLANK + reference.seq[:300] + UNI13_RC + FLANK
        ref = with_site(reference, 300, site)
        aln = exact_alignment(ref, read, 30, 0, 300)
        (unit,), _, _ = units_of(ref, params, [aln])
        assert (unit.right.call, unit.right.pos) == (call, 299)


def test_3_prime_end_of_a_deletion_read_beside_its_primer(reference, params):
    # 5 template bases beside the terminus between the alignment and the
    # primer, too few to align: not a primer-like site, so the read
    # bases beside the primer are the template at the terminus, and the
    # read lacks the bases between
    read = FLANK + reference.seq[:300] + reference.seq[582:] + \
        revcomp(FLANK)
    aln = exact_alignment(reference, read, 30, 0, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.right.origin, unit.right.pos) == ("terminal", 586)
    assert unit.category == "deletion"
    (start, end), = unit.deletions
    assert start == 300 and 575 <= end <= 582


def test_5_prime_end_needs_no_primer_like_site(reference, params):
    # the same read at the 5' end keeps its place, inside the segment
    read = FLANK + UNI12 + reference.seq[13:18] + reference.seq[300:] + \
        revcomp(FLANK)
    aln = exact_alignment(reference, read, 47, 300, 300)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.left.origin, unit.left.pos) == ("internal", 295)


def test_3_prime_site_whose_template_resembles_the_terminus(reference,
                                                           params):
    # the template before a real site reads like the template beside
    # the terminus; the read bases are those of the place: internal
    ref = with_site(reference, 288, reference.seq[575:587] + "CCTGGGTTTTGCT")
    read = FLANK + ref.seq[:300] + UNI13_RC + FLANK
    aln = exact_alignment(ref, read, 30, 0, 300)
    (unit,), _, _ = units_of(ref, params, [aln])
    assert (unit.right.call, unit.right.pos) == ("internal", 299)


def test_3_prime_read_ending_at_genome_like_the_primer(reference, params):
    # the genome beyond the place is Uni13 with 2 differences: a read
    # which carries the genome there has no primer; one which differs
    # from the genome and from the primer at one base each is
    # undetermined; the primer itself is internal
    site = "CCTTGTTTCTAAA"
    ref = with_site(reference, 300, site)
    for stretch, call in ((site, "no primer"),
                          ("CCTTGTTTCTACA", "undetermined"),
                          (UNI13_RC, "internal")):
        read = FLANK + ref.seq[:300] + stretch + FLANK
        aln = exact_alignment(ref, read, 30, 0, 300)
        (unit,), _, _ = units_of(ref, params, [aln])
        assert unit.right.call == call


def test_3_prime_genome_like_end_beside_another_alignment(reference,
                                                         params):
    # a read which carries the genome like the primer at the end of an
    # alignment has no primer there, as any end; beside another
    # alignment of the read (a rearranged read) it is undetermined
    site = "CCTTGTTTCTAAA"
    ref = with_site(reference, 300, site)
    read = FLANK + ref.seq[:300] + site + ref.seq[100:200]
    first = exact_alignment(ref, read, 30, 0, 300)
    second = exact_alignment(ref, read, 30 + 300 + len(site), 100, 100)
    (unit, _), _, _ = units_of(ref, params, [first, second])
    assert unit.right.call == "undetermined"
    (unit,), _, _ = units_of(ref, params, [exact_alignment(
        ref, FLANK + ref.seq[:300] + site + FLANK, 30, 0, 300)])
    assert unit.right.call == "no primer"


def test_primer_far_before_an_alignment_is_searched_in_the_read_end(
        reference, params):
    # a primer-like stretch before the alignment, with other bases
    # between: within the last READ_END bases of the read it leaves the
    # end undetermined (the mapping cannot say where the end lies);
    # farther in the read it is a chance match and the end has no primer
    for at, call in ((20, "undetermined"),
                     (READ_END + PRIMER_LEN, "no primer"),
                     (READ_END + 2 * PRIMER_LEN, "no primer")):
        before = random_seq(at, 5) + UNI12 + random_seq(80, 6)
        read = before + reference.seq[300:]
        aln = exact_alignment(reference, read, len(before), 300, 300)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert unit.left.call == call, at


def test_3_prime_uni13_searched_before_uni12(reference, params):
    # read ends at the terminus: Uni13 with 2 errors (as close to
    # Uni12) and with 3 (1 from Uni12) is Uni13; with 5 errors from
    # each it is no primer, and the end, in the terminal window,
    # undetermined
    for primer, kind, call in (("CCTGCTTCTACT", "13", "terminal"),
                               ("CCTGCTTTGCTACT", "13", "terminal"),
                               ("CCAGGTAGCAAAA", "none", "undetermined")):
        read = FLANK + reference.seq[:587] + primer + FLANK
        aln = exact_alignment(reference, read, 30, 0, 587)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert (unit.right.kind, unit.right.call) == (kind, call)


def test_3_prime_uni13_with_3_edits_only_whole(reference, params):
    # Uni13 whole with 3 substitutions at the terminus is terminal, with
    # 4 it is no primer found; cut short at the end of the read (3 outer
    # bases missing, which count as edits) and not covered by the
    # alignment it is no primer found either; the end, where a primer
    # may lie, is undetermined
    for primer, flank, kind, call in (
            ("CCATGATTGTACT", FLANK, "13", "terminal"),
            ("CCATGATTGTAGT", FLANK, "none", "undetermined"),
            ("CCTTGTTTCT", "", "none", "undetermined")):
        read = FLANK + reference.seq[:587] + primer + flank
        aln = exact_alignment(reference, read, 30, 0, 587)
        (unit,), _, _ = units_of(reference, params, [aln])
        assert (unit.right.kind, unit.right.call) == (kind, call)


def test_3_prime_uni12_beside_the_terminal_template_is_no_terminus(
        reference, params):
    # the read bases between Uni12 and a distant alignment are the
    # template beside the 3' terminus: at the 3' end Uni12 is no primer
    # of a terminus, and the end is undetermined
    read = FLANK + reference.seq[:200] + reference.seq[560:587] + \
        revcomp(UNI12) + FLANK
    aln = exact_alignment(reference, read, 30, 0, 200)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert (unit.right.kind, unit.right.call) == ("12", "undetermined")


def test_parts_shorter_than_the_minimum_are_found(reference, params):
    # a read with two deletions: 150, 60 and 150 bases of the reference
    read = (FLANK + reference.seq[:150] + reference.seq[250:310]
            + reference.seq[450:] + FLANK)
    first = exact_alignment(reference, read, 30, 0, 150)
    middle = exact_alignment(reference, read, 180, 250, 60)
    last = exact_alignment(reference, read, 240, 450, 150)
    (unit,), _, _ = units_of(reference, params, [first, middle, last])
    assert unit.deletions == [(150, 250), (310, 450)]
    assert unit.short_parts(150) == [(250, 310, True)]
    assert unit.short_parts(50) == []
    assert unit.short_parts(None) == []
    assert unit.cut_class(150) == "cut_short_between"
    assert unit.cut_class(50) == "cut"
    assert unit.cut_class(None) == "cut"


def test_a_read_without_deletion_has_no_short_part(reference, params):
    read = FLANK + reference.seq[:100] + FLANK
    aln = exact_alignment(reference, read, 30, 0, 100)
    (unit,), _, _ = units_of(reference, params, [aln])
    assert unit.short_parts(150) == []


def test_a_short_part_at_the_end_of_the_template(reference, params):
    # 100 bases of the reference, a deletion, then 300
    read = FLANK + reference.seq[:100] + reference.seq[300:600] + FLANK
    first = exact_alignment(reference, read, 30, 0, 100)
    second = exact_alignment(reference, read, 130, 300, 300)
    (unit,), _, _ = units_of(reference, params, [first, second])
    assert unit.short_parts(150) == [(0, 100, False)]
    assert unit.cut_class(150) == "cut_short_end"
