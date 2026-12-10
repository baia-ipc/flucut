/* (c) 2026 Giorgio Gonnella */

/*
   Unit tests of where a read lies on its reference and of its category
   (read-cover.h).
*/

#include <string.h>
#include "read-cover.h"
#include "read-cover-test.h"
#include "test.h"

/* an amplicon of <span> bases with both primers found, no end located */
static amplicon_t test_amplicon(long span) {
  amplicon_t a;
  memset(&a, 0, sizeof(a));
  a.strand = STRAND_PLUS;
  a.left.found = a.right.found = true;
  a.keep_from = 30;
  a.keep_to = 30 + span - 1;
  return a;
}

/* the end <end> mapped at <pos> of the reference 0 (of 2000 bases) */
static void test_map(amplicon_end_t *end, long pos, end_origin_t origin) {
  end->origin = origin;
  end->ref.mapped = true;
  end->ref.ref_index = 0;
  end->ref.ref_len = 2000;
  end->ref.ref_start = pos;
}

/* the category of <a> on <refs> */
static size_t test_category(const fasta_t *refs, const amplicon_t *a,
    read_cover_t *c) {
  read_cover_locate(refs, NULL, a, c);
  return read_cover_category(c);
}

static void test_names(void) {
  test_eq_str(read_category_name(READ_CATEGORY_TERMINAL_5P), "terminal_5p");
  test_eq_str(read_category_name(READ_CATEGORY_INTERNAL_5P), "internal_5p");
  test_eq_str(read_category_name(READ_CATEGORY_INTERNAL_3P), "internal_3p");
  test_eq_str(read_category_name(READ_CATEGORY_DELETION), "deletion");
  test_eq_str(read_category_name(READ_CATEGORY_FRAGMENT), "fragment");
  test_eq_str(read_category_name(READ_CATEGORY_UNPLACED_AMPLICON),
              "unplaced_amplicon");
  test_eq_str(read_category_name(READ_CATEGORY_UNPLACED_FRAGMENT),
              "unplaced_fragment");
  test_eq_size(READ_N_CATEGORIES, 7);
}

/* the reads nothing in the references places */
static void test_unplaced(const fasta_t *refs, char *seq, char *seq2) {
  read_cover_t c;
  /* no references, or nothing located: an unplaced fragment */
  amplicon_t a = test_amplicon(300);
  test_assert(!read_cover_locate(NULL, NULL, &a, &c));
  test_eq_size(read_cover_category(&c), READ_CATEGORY_UNPLACED_FRAGMENT);
  test_assert(!read_cover_locate(refs, NULL, &a, &c));
  test_eq_size(read_cover_category(&c), READ_CATEGORY_UNPLACED_FRAGMENT);
  /* a complete amplicon of the length of a segment, on no segment of
     the references: an unplaced amplicon, and it covers nothing */
  a = test_amplicon(1050);
  test_assert(!read_cover_locate(refs, NULL, &a, &c));
  test_eq_size(read_cover_category(&c), READ_CATEGORY_UNPLACED_AMPLICON);
  test_assert(!c.located);
  test_eq_long(c.from, 0);
  test_eq_long(c.to, 0);
  /* the same with its 3' end classified as internal but its probe not
     mapped (which the analysis does not report, see amplicon.h): the
     probe is the evidence, so the read is still not placed */
  a.right.origin = ORIGIN_INTERNAL;
  test_eq_size(test_category(refs, &a, &c),
               READ_CATEGORY_UNPLACED_AMPLICON);
  /* not if its length is too far from that of any segment, or as near
     to that of two */
  a = test_amplicon(1100);
  test_eq_size(test_category(refs, &a, &c),
               READ_CATEGORY_UNPLACED_FRAGMENT);
  fasta_record_t close[2] = {{"r0", "", seq, 1040}, {"r1", "", seq2, 1000}};
  fasta_t close_refs = {close, 2};
  a = test_amplicon(1010);
  test_eq_size(test_category(&close_refs, &a, &c),
               READ_CATEGORY_UNPLACED_FRAGMENT);
  /* unless they are of the same segment: the nearest */
  close[0].description = "A/x/1/2000(H1N1) segment 4";
  close[1].description = "A/y/2/2001(H3N2) segment 4";
  test_eq_size(test_category(&close_refs, &a, &c),
               READ_CATEGORY_UNPLACED_AMPLICON);
  close[1].description = "A/y/2/2001(H3N2) segment 6";
  test_eq_size(test_category(&close_refs, &a, &c),
               READ_CATEGORY_UNPLACED_FRAGMENT);
  /* one primer only, whatever its length: an unplaced fragment */
  a = test_amplicon(1050);
  a.right.found = false;
  test_eq_size(test_category(refs, &a, &c),
               READ_CATEGORY_UNPLACED_FRAGMENT);
}

/* the reads classified by their 5' end, with no internal 3' end */
static void test_five_prime(const fasta_t *refs) {
  read_cover_t c;
  /* both ends mapped, as far apart as the template: full, by strand */
  amplicon_t a = test_amplicon(2000);
  test_map(&a.left, 0, ORIGIN_TERMINAL);
  test_map(&a.right, 1999, ORIGIN_TERMINAL);
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_size(c.cover, COVER_TERMINAL_PLUS);
  a.strand = STRAND_MINUS;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_size(c.cover, COVER_TERMINAL_MINUS);
  /* much farther apart than the template: a deletion, half of the
     template on each side, or the flanks up to the junction */
  a = test_amplicon(400);
  test_map(&a.left, 0, ORIGIN_TERMINAL);
  test_map(&a.right, 1999, ORIGIN_TERMINAL);
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_DELETION);
  test_eq_long(c.from, 0);
  test_eq_long(c.left_to, 200);
  test_eq_long(c.right_from, 1800);
  test_eq_long(c.to, 2000);
  a.junction = (junction_t){.found = true, .left_to = 100,
                            .right_from = 1700};
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_DELETION);
  test_eq_long(c.left_to, 100);
  test_eq_long(c.right_from, 1700);
  /* the left end internal: internal priming, forward and reverse */
  a = test_amplicon(300);
  test_map(&a.left, 1000, ORIGIN_INTERNAL);
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_size(c.cover, COVER_INTERNAL_5P_PLUS);
  test_eq_long(c.from, 1000);
  test_eq_long(c.to, 1300);
  a.left.ref.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_long(c.from, 701);
  test_eq_long(c.to, 1001);
  /* located by an end, but without a 5' primer: a fragment */
  a.left.found = false;
  a.left.inner = a.left.ref;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_FRAGMENT);
  test_assert(c.located);
  test_eq_size(c.cover, COVER_NO_PRIMER);
  /* the right end only, at a terminus: the 5' end is where the length
     puts it, here far from the end of the reference (internal), then at
     it (full) */
  a = test_amplicon(300);
  test_map(&a.right, 100, ORIGIN_TERMINAL);
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_long(c.from, 100);
  test_eq_long(c.to, 400);
  a.right.ref.ref_start = 1690;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  a.left.found = false;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_FRAGMENT);
  /* placed by a probe from inside the read */
  a = test_amplicon(300);
  a.placement = (placement_t){.found = true, .ref_index = 0,
                              .ref_len = 2000, .from = 500, .to = 800};
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  a.placement.from = 10;
  a.placement.to = 310;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  a.left.found = false;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_FRAGMENT);
}

/* a read of the plus strand of its amplicon which starts at the terminus
   of the reference 0 and ends 1200 bases in; the probe of its 3' end is
   read from the primer into the template, so it maps to the minus
   strand of the reference, its position that of the last template base
   (see reference_hit_t) */
static amplicon_t test_three_prime(end_origin_t right) {
  amplicon_t a = test_amplicon(1200);
  test_map(&a.left, 0, ORIGIN_TERMINAL);
  test_map(&a.right, 1199, right);
  a.right.ref.reverse = true;
  return a;
}

/* the reads whose 3' end was internally primed */
static void test_internal_3p(const fasta_t *refs) {
  read_cover_t c;
  /* the 5' end at the terminus, the 3' end internal: on each strand */
  amplicon_t a = test_three_prime(ORIGIN_INTERNAL);
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_3P);
  test_eq_size(c.cover, COVER_INTERNAL_3P_PLUS);
  test_eq_long(c.from, 0);
  test_eq_long(c.to, 1200);
  a.strand = STRAND_MINUS;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_3P);
  test_eq_size(c.cover, COVER_INTERNAL_3P_MINUS);
  test_eq_long(c.from, 0);
  test_eq_long(c.to, 1200);
  /* the 3' end at the terminus: full */
  a = test_three_prime(ORIGIN_TERMINAL);
  a.right.ref.ref_start = 1999;
  a.keep_to = a.keep_from + 1999;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  /* a 3' primer whose probe did not map: unknown origin, whatever the
     position the length gives the end (here 1200 bases in) */
  a = test_three_prime(ORIGIN_UNKNOWN);
  a.right.ref.mapped = false;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_size(c.cover, COVER_TERMINAL_PLUS);
  test_eq_long(c.to, 1200);
  /* ... also where it was located from inside the read */
  a.right.inner = a.left.ref;
  a.right.inner.ref_start = 1199;
  a.right.inner.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.to, 1200);
  /* no 3' primer: a read ending inside the segment is a broken
     molecule, not an internally primed one */
  a.right.found = false;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  /* no 5' primer: a fragment, unless the 3' end was internally primed */
  a = test_three_prime(ORIGIN_INTERNAL);
  a.left.found = false;
  a.left.inner = a.left.ref;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_3P);
  test_eq_size(c.cover, COVER_INTERNAL_3P_PLUS);
  a.right.origin = ORIGIN_TERMINAL;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_FRAGMENT);
  /* both ends internally primed: the 5' end decides (internal) */
  a = test_three_prime(ORIGIN_INTERNAL);
  test_map(&a.left, 300, ORIGIN_INTERNAL);
  a.keep_to = a.keep_from + 899;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_size(c.cover, COVER_INTERNAL_5P_PLUS);
  /* ... also where the 5' origin is inferred from its position (its
     probe not mapped, the read placed by its 3' end and its length) */
  a.left.ref.mapped = false;
  a.left.origin = ORIGIN_UNKNOWN;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_long(c.from, 300);
  /* ... and the 5' end at a terminus by its position: internal_3p */
  a.keep_to = a.keep_from + 1199;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_3P);
  test_eq_long(c.from, 0);
  /* the 3' end primed by a primer of the left end facing the layout
     (no primer of the right end): its probe decides as that of a right
     end, in a read placed by its other end; it does not place a read */
  a = test_three_prime(ORIGIN_INTERNAL);
  a.right.found = a.right.ref.mapped = false;
  a.facing = (amplicon_facing_t){.found = true, .origin = ORIGIN_INTERNAL,
                                 .ref = a.left.ref};
  a.facing.ref.ref_start = 1199;
  a.facing.ref.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_3P);
  test_eq_long(c.to, 1200);
  a.left.found = a.left.ref.mapped = false;
  test_eq_size(test_category(refs, &a, &c),
               READ_CATEGORY_UNPLACED_FRAGMENT);
  /* ... at a terminus, or not located: as without it */
  a = test_three_prime(ORIGIN_INTERNAL);
  a.right.found = false;
  a.facing = (amplicon_facing_t){.found = true, .origin = ORIGIN_TERMINAL};
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  a.facing.origin = ORIGIN_UNKNOWN;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  /* a 5' end read backwards (its probe maps at the last bases of the
     reference, on a read of the plus strand): the read starts at its 3'
     end, and an internal facing primer is its 5' end */
  a = test_three_prime(ORIGIN_INTERNAL);
  a.right.found = a.right.ref.mapped = false;
  a.facing = (amplicon_facing_t){.found = true, .origin = ORIGIN_INTERNAL,
                                 .ref = a.left.ref};
  a.facing.ref.ref_start = 1199;
  a.facing.ref.reverse = true;
  test_map(&a.left, 1999, ORIGIN_UNKNOWN);
  a.left.ref.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_INTERNAL_5P);
  test_eq_size(c.cover, COVER_INTERNAL_5P_MINUS);
  /* ... but not where the facing primer is not internal */
  a.facing.origin = ORIGIN_UNKNOWN;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  /* the primer of the right end decides where there is one */
  a = test_three_prime(ORIGIN_TERMINAL);
  a.right.ref.ref_start = 1999;
  a.keep_to = a.keep_from + 1999;
  a.facing = (amplicon_facing_t){.found = true, .origin = ORIGIN_INTERNAL,
                                 .ref = a.right.ref};
  a.facing.ref.ref_start = 1199;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  /* an internal deletion decides over an internal 3' end */
  a = test_three_prime(ORIGIN_INTERNAL);
  a.keep_to = a.keep_from + 399;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_DELETION);
  test_eq_size(c.cover, COVER_DELETION);
}

/* the bases of the read on the reference, with the conserved terminus
   kept at the ends placed by their probe */
static void test_depth_span(const fasta_t *refs) {
  read_cover_t c;
  /* without a kept terminus the depth span is the span */
  amplicon_t a = test_amplicon(1975);
  test_map(&a.left, 12, ORIGIN_TERMINAL);
  test_map(&a.right, 1986, ORIGIN_TERMINAL);
  a.right.ref.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.depth_from, c.from);
  test_eq_long(c.depth_to, c.to);
  /* both ends placed: each moves its side out by its terminus, to the
     ends of the reference */
  a.left.terminus_kept = 12;
  a.right.terminus_kept = 13;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.from, 12);
  test_eq_long(c.to, 1987);
  test_eq_long(c.depth_from, 0);
  test_eq_long(c.depth_to, 2000);
  /* the same for an amplicon on the minus strand of the reference, whose
     probes read the other way */
  a.left.ref.reverse = true;
  a.right.ref.reverse = false;
  a.left.ref.ref_start = 1987;
  a.right.ref.ref_start = 13;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.from, 13);
  test_eq_long(c.to, 1988);
  test_eq_long(c.depth_from, 0);
  test_eq_long(c.depth_to, 2000);
  /* the flanks of a deletion reach the ends too */
  a = test_amplicon(400);
  test_map(&a.left, 12, ORIGIN_TERMINAL);
  test_map(&a.right, 1986, ORIGIN_TERMINAL);
  a.right.ref.reverse = true;
  a.left.terminus_kept = 12;
  a.right.terminus_kept = 13;
  a.junction = (junction_t){.found = true, .left_to = 100,
                            .right_from = 1700};
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_DELETION);
  test_eq_long(c.depth_from, 0);
  test_eq_long(c.left_to, 100);
  test_eq_long(c.right_from, 1700);
  test_eq_long(c.depth_to, 2000);
  /* one end places the span, whose length includes the terminus: the
     span moves out as a whole, on either strand */
  a = test_amplicon(300);
  test_map(&a.left, 112, ORIGIN_TERMINAL);
  a.left.terminus_kept = 12;
  a.right.found = false;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.from, 112);
  test_eq_long(c.to, 412);
  test_eq_long(c.depth_from, 100);
  test_eq_long(c.depth_to, 400);
  a.left.ref.reverse = true;
  test_eq_size(test_category(refs, &a, &c), READ_CATEGORY_TERMINAL_5P);
  test_eq_long(c.depth_from, 113 - 300 + 12);
  test_eq_long(c.depth_to, 113 + 12);
  /* a position found from inside the read is not the probe of the end:
     no terminus is added */
  a = test_amplicon(300);
  a.left.inner = (reference_hit_t){.mapped = true, .ref_index = 0,
                                   .ref_len = 2000, .ref_start = 500};
  a.left.terminus_kept = 12;
  a.right.found = false;
  test_category(refs, &a, &c);
  test_eq_long(c.depth_from, c.from);
  test_eq_long(c.depth_to, c.to);
}

void read_cover_test(void) {
  static char seq[2001], seq2[1001];
  memset(seq, 'A', 2000);
  memset(seq2, 'A', 1000);
  fasta_record_t recs[2] = {{"r0", "", seq, 2000}, {"r1", "", seq2, 1000}};
  fasta_t refs = {recs, 2};
  test_names();
  test_unplaced(&refs, seq, seq2);
  test_five_prime(&refs);
  test_internal_3p(&refs);
  test_depth_span(&refs);
}
