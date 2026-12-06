/* (c) 2026 Giorgio Gonnella */

/* Unit tests of the origin of the 3' end of a read (end-three-prime.h) */

#include <stdio.h>
#include <string.h>
#include "end-origin-fixture.h"
#include "end-three-prime-test.h"
#include "test.h"

/* a primer-like site of the genome near the end of a read without a
   primer is not a primer when the read runs through it; at a read which
   ends there, the match is a primer of the left end, but its place is not
   known, as the read is as close to the genome as to the primer */
static void test_genome_site(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.*s", UNI12, SITE + 12 + 20,
           f->interior);
  const amplicon_t *r = run(f, read);
  test_assert(r->left.found && r->left.origin == ORIGIN_TERMINAL);
  test_assert(!r->right.found);
  test_assert(!r->facing.found);
  test_eq_long(r->keep_to, (long)strlen(read) - 1);
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, SITE + 12, f->interior,
           "GATCGGAAGAGCACACGTCT");
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_UNKNOWN);
  /* GENOME_MIN_OUTSIDE bases of the genome after the site, one of them
     differing from the reference (the sample, or an error of the read):
     the read runs on past it; with fewer, it ends at the site */
  snprintf(read, sizeof(read), "%s%.*s", UNI12, SITE + 12 + 4,
           f->interior);
  read[strlen(read) - 2] = read[strlen(read) - 2] == 'A' ? 'C' : 'A';
  r = run(f, read);
  test_assert(!r->facing.found);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, SITE + 12 + 3,
           f->interior);
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_UNKNOWN);
}

/* the bases after a primer-like site which runs on the reference are
   compared with the genome after it: the errors of the site as a primer
   are no allowance for them, and the read runs on past the site if its
   first GENOME_MIN_OUTSIDE or more bases continue the genome, whatever
   follows them */
static void test_bases_after_site(fixture_t *f) {
  char read[INTERIOR + 128];
  size_t end = SITE_ERRORS + strlen(RC_UNI12_ERRORS);
  /* four bases after the site, three of them differing from the genome:
     a primer at the end of the read (the read has the primer, which
     differs from the genome there at two bases) */
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end + 4, f->interior);
  memcpy(read + strlen(UNI12) + SITE_ERRORS, RC_UNI12, strlen(RC_UNI12));
  for (size_t i = end + 1; i < end + 4; i++) {
    char *b = read + strlen(UNI12) + i;
    *b = *b == 'A' ? 'C' : 'A';
  }
  const amplicon_t *r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  /* five bases of the genome after the site, then others: the read runs
     on past the site */
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, SITE + 12 + 5,
           f->interior, "GATCGGA");
  r = run(f, read);
  test_assert(!r->facing.found);
}

/* a read which ends at a primer-like site of the genome with the bases
   of the genome there, which differ from the primer at two of them, has
   no primer there; with one of the two bases of the primer, it is as
   close to the primer as to the genome: the primer is kept, but its place
   is not known */
static void test_read_like_genome(fixture_t *f) {
  char read[INTERIOR + 128];
  size_t end = SITE_ERRORS + strlen(RC_UNI12_ERRORS);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end, f->interior);
  const amplicon_t *r = run(f, read);
  test_assert(!r->facing.found);
  read[strlen(UNI12) + SITE_ERRORS + 4] = RC_UNI12[4];
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_UNKNOWN);
  /* the same at a site like Uni13, a primer of the right end */
  end = SITE_13 + strlen(RC_UNI13_ERRORS);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end, f->interior);
  r = run(f, read);
  test_assert(!r->right.found);
  memcpy(read + strlen(UNI12) + SITE_13, RC_UNI13, strlen(RC_UNI13));
  r = run(f, read);
  test_assert(r->right.found);
  test_assert(r->right.origin == ORIGIN_INTERNAL);
  /* a genome which differs from the primer only in the length of a run
     of one base: the read does not tell them apart, and the place is not
     known */
  end = SITE_RUN + strlen(RC_UNI12_RUN);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end, f->interior);
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_UNKNOWN);
}

/* a primer at the 3' end of a read placed where the genome beside it is
   not the 3' end of the primer: no primer can prime there, and the place
   is not known (the primer is removed whole); after PRIMED_3 bases, where
   the genome is, the end is internal */
static void test_place_primes(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.220s%s", UNI12, f->interior + 100,
           RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found);
  test_assert(r->right.origin == ORIGIN_UNKNOWN);
  test_assert(!r->right.ref.mapped);
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, PRIMED_3 - 100,
           f->interior + 100, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
}

/* a read with an internal deletion which keeps only the last eight
   bases of the template next to its 3' primer: its probe is located at
   the far flank, where the bases before the site are like those eight,
   but the end is terminal, and the read is cut at its junction; so it
   is if the rest of the probe differs from the place found too, as the
   eight bases are those of the terminus and not of the place
   (end-three-prime.h) */
static void test_junction_next_to_primer(fixture_t *f) {
  char read[INTERIOR + 128];
  const char *last8 = f->interior + INTERIOR - 8;
  snprintf(read, sizeof(read), "%s%.*s%.8s%s", UNI12, JUNCTION - 8,
           f->interior, last8, RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_eq_long(r->right.ref.ref_start, 12 + INTERIOR - 1);
  test_assert(r->junction.found);
  for (size_t i = 12 + JUNCTION - 40; i < 12 + JUNCTION - 8; i += 3)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  r = run(f, read);
  test_assert(r->right.found);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
}

/* the same with the last 18 bases of the template next to the primer,
   and three differences from the reference in the 14 bases of the probe
   after them: the far flank is located by the 32 bases of the read after
   the flank (three differences), not by those 14 alone */
static void test_long_flank_next_to_primer(fixture_t *f) {
  char read[INTERIOR + 128];
  const char *last18 = f->interior + INTERIOR - 18;
  snprintf(read, sizeof(read), "%s%.*s%.18s%s", UNI12, JUNCTION - 8,
           f->interior, last18, RC_UNI13);
  for (size_t i = 12 + JUNCTION - 8 - 13; i < 12 + JUNCTION - 8; i += 5)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_assert(r->junction.found);
}

/* a read with an internal deletion which keeps the last 7 bases of the
   template next to its 3' primer (too few for the junction next to the
   primer of end_origin_flank_at_terminus()): the bases are the template
   at the terminus and not at the place found, so the end is terminal,
   and the read is cut at its junction; with the 7 bases of the place
   instead, it is internal, also with one of them differing (an error
   of the read); with 6 bases which are neither, the place stands */
static void test_terminus_beside_primer(fixture_t *f) {
  enum { AT = 350 };
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.*s%.7s%s", UNI12, AT - 100,
           f->interior + 100, f->interior + INTERIOR - 7, RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_eq_long(r->right.ref.ref_start, 12 + INTERIOR - 1);
  test_assert(r->junction.found);
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, AT + 7 - 100,
           f->interior + 100, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
  char *b = read + strlen(UNI12) + AT + 7 - 100 - 3;
  *b = *b == 'A' ? 'C' : 'A';
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
  snprintf(read, sizeof(read), "%s%.*s%s%s", UNI12, AT - 100,
           f->interior + 100, "GTCAGT", RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_INTERNAL);
}

/* a read with an internal deletion which keeps the last 5 bases of the
   template next to its 3' primer, its far flank at PRIMED_3_UNLIKE,
   where the 5 bases before the place are those but one: the bases fit
   the terminus by one difference fewer than the place found, which is
   enough as the genome beyond the place, though the primer can prime
   there, is not like the terminus (end-three-prime.h); the end is
   terminal. With the 5 bases of the place, it is internal */
static void test_terminus_one_difference(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.*s%.5s%s", UNI12, PRIMED_3_UNLIKE - 105,
           f->interior + 100, f->interior + INTERIOR - 5, RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_eq_long(r->right.ref.ref_start, 12 + INTERIOR - 1);
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, PRIMED_3_UNLIKE - 100,
           f->interior + 100, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
}

/* a read which runs on past the facing site of SITE_ERRORS after seven
   bases which are not the genome (an insertion of the sample, errors of
   the read): the 18 bases of the genome further on show that the read
   has no primer there */
static void test_genome_further_on(fixture_t *f) {
  char read[INTERIOR + 128];
  size_t end = SITE_ERRORS + strlen(RC_UNI12_ERRORS);
  snprintf(read, sizeof(read), "%s%.*s%s%.18s", UNI12, (int)end,
           f->interior, "CCTTGCC", f->interior + end);
  const amplicon_t *r = run(f, read);
  test_assert(!r->facing.found);
}

void end_three_prime_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  fixture_t f;
  fixture_init(&f, logger);
  test_genome_site(&f);
  test_bases_after_site(&f);
  test_read_like_genome(&f);
  test_place_primes(&f);
  test_junction_next_to_primer(&f);
  test_long_flank_next_to_primer(&f);
  test_terminus_beside_primer(&f);
  test_terminus_one_difference(&f);
  test_genome_further_on(&f);
  fixture_free(&f);
  delete_logger(logger);
}
