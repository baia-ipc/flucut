/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon.h"
#include "end-origin-fixture.h"
#include "end-origin-test.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"
#include "sequtil.h"
#include "test.h"

/* at the 5' end, all the bases before a primer-like site are compared
   with the genome: a read with four bases of the genome before a site
   like Uni12 (one difference), and eight others before them, is primed
   there */
static void test_bases_before_site_5(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%.*s", 300, f->interior + SITE_12 - 12);
  for (size_t i = 0; i < 8; i++)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  const amplicon_t *r = run(f, read);
  test_assert(r->left.found);
  test_assert(r->left.origin == ORIGIN_INTERNAL);
}

/* a few bases of a primer at the end of a read, the rest overhanging
   it, are a primer at a terminal end only */
static void test_short_overhang(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.300s%.5s", UNI12, f->interior + 100,
           RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(!r->right.found);
  snprintf(read, sizeof(read), "%s%.300s%.5s", UNI12,
           f->interior + INTERIOR - 300, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_TERMINAL);
}

/* at an internal place, the bases of a primer at the end of a read, the
   rest overhanging it, are a primer only if INTERNAL_MIN_INSIDE or more
   are inside the read; and the place is known only if the whole terminus
   is found with at most WHOLE_MAX_EDITS edits, the bases cut off counted
   as edits (end-three-prime.h) */
static void test_internal_overhang(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.300s%.9s", UNI12, f->interior + 100,
           RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(!r->right.found);
  snprintf(read, sizeof(read), "%s%.300s%.10s", UNI12, f->interior + 100,
           RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_UNKNOWN);
  snprintf(read, sizeof(read), "%s%.300s%.11s", UNI12, f->interior + 100,
           RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
}

/* the tailed primer of the right end (reverse-complemented, its
   terminus first) with <errors> substitutions in its terminus */
static void tailed_primer(char *out, int errors) {
  strcpy(out, RC_UNI13 "GATCACGCGT");
  for (int i = 0; i < errors; i++) {
    size_t k = 1 + 4 * (size_t)i;
    out[k] = out[k] == 'A' ? 'C' : 'A';
  }
}

/* at an internal place a primer has at most
   INTERNAL_MAX_TERMINUS_ERRORS errors in its terminus, whatever its tail
   allows; at a terminal one it keeps the errors of the whole primer */
static void test_terminus_errors(fixture_t *f) {
  char read[INTERIOR + 128], primer[32];
  tailed_primer(primer, 2);
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12, f->interior + 100,
           primer);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
  test_eq_long(r->right.hit.terminus_errors, 2);
  tailed_primer(primer, 3);
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12, f->interior + 100,
           primer);
  r = run(f, read);
  test_assert(!r->right.found);
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12,
           f->interior + INTERIOR - 300, primer);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_TERMINAL);
}

/* an untailed Uni13 primer with two errors is found at the right end
   (the default scheme has the bare terminus beside the tailed primer),
   and the terminal window is counted from the terminus of the
   reference: a site 15 bases inside the segment is internal */
static void test_right_end(fixture_t *f) {
  char read[INTERIOR + 128], primer[] = RC_UNI13;
  primer[3] = 'A';
  primer[9] = 'G';
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12,
           f->interior + INTERIOR - 300, primer);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_TERMINAL);
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12,
           f->interior + INTERIOR - 315, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_INTERNAL);
  snprintf(read, sizeof(read), "%s%.300s%s", UNI12,
           f->interior + INTERIOR - 305, RC_UNI13);
  r = run(f, read);
  test_assert(r->right.found && r->right.origin == ORIGIN_TERMINAL);
}

/* a primer-like site of the genome where the reference matched best by
   the probe differs from the read, but another reference of the segment
   has the read's bases: a read which runs on past the site has no primer
   there; at a read which ends at the site the primer is kept, but its
   place is not known, as the read is as close to that genome as to the
   primer (end_three_prime_place_unknown()) */
static void test_genome_in_other_reference(Logger *logger) {
  enum { N = 600, AT = 400 };
  static char interior[N + 1], best[N + 64], other[N + 64],
              read[N + 128];
  random_seq(interior, N, 23);
  snprintf(best, sizeof(best), "%s%s%s", UNI12, interior, RC_UNI13);
  /* the site, in the read: Uni12 reverse-complemented, one difference */
  char site[] = RC_UNI12;
  site[5] = site[5] == 'A' ? 'C' : 'A';
  /* the other reference has the site, and three differences from the
     read in the probe before it */
  memcpy(other, best, sizeof(best));
  memcpy(other + 12 + AT, site, strlen(site));
  for (size_t i = 12 + AT - 28; i < 12 + AT; i += 6)
    other[i] = other[i] == 'A' ? 'C' : 'A';
  fasta_record_t records[2] = {
    {.name = "best", .description =
       "Influenza A virus (A/x/1/2000(H3N2)) segment 4 hemagglutinin",
     .seq = best, .seq_len = strlen(best)},
    {.name = "other", .description =
       "Influenza A virus (A/y/1/2001(H3N2)) segment 4 hemagglutinin",
     .seq = other, .seq_len = strlen(other)}};
  fasta_t fasta = {.records = records, .n_records = 2};
  reference_index_t *index = reference_index_new(&fasta);
  reference_set_t *refs = reference_set_new(index,
      REFERENCE_DEFAULT_PROBE_LEN, REFERENCE_DEFAULT_MAX_ERROR_RATE);
  scheme_t *scheme = scheme_new_builtin(SCHEME_DEFAULT_A, logger);
  amplicon_analyzer_t *a = amplicon_analyzer_new(scheme, 0.2,
      TRIM_TERMINUS, AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(a, refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
  /* the read runs on past the site, without a primer at its end */
  snprintf(read, sizeof(read), "%s%.*s%s%.15s", UNI12, AT, interior, site,
           interior + AT + 12);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found);
  test_assert(!r->facing.found);
  /* the read ends at the site */
  snprintf(read, sizeof(read), "%s%.*s%s", UNI12, AT, interior, site);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_UNKNOWN);
  amplicon_analyzer_delete(a);
  scheme_delete(scheme);
  reference_set_delete(refs);
  reference_index_delete(index);
}

/* a site of internal priming whose bases next to the primer are like
   the template at the terminus, in a sample which differs from the
   reference there (four differences in the SITE_LIKE bases before the
   primer): the flank fits the terminus better than the site, but the
   read runs on from the rest of its probe into the flank, collinear
   with the reference, over JUNCTION_COLLINEAR_BASES bases or more,
   leaving fewer than JUNCTION_FLANK_BASES of it: the end is internal at
   the 5' end; at the 3' end the flank is the template at the terminus
   and differs from that at the place, which makes the end terminal
   whatever the rest of the probe (end-three-prime.h) */
static void test_internal_site_like_terminus(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.*s%.*s%s", UNI12,
           SITE_3 - SITE_LIKE, f->interior, SITE_LIKE,
           f->interior + INTERIOR - SITE_LIKE, RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  snprintf(read, sizeof(read), "%s%.*s%s%s", UNI12, SITE_LIKE, f->interior,
           f->interior + SITE_5 + SITE_LIKE, RC_UNI13);
  r = run(f, read);
  test_assert(r->left.found && r->left.ref.mapped);
  test_assert(r->left.origin == ORIGIN_INTERNAL);
  test_assert(!r->junction.found);
}

void end_origin_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  fixture_t f;
  fixture_init(&f, logger);
  test_bases_before_site_5(&f);
  test_short_overhang(&f);
  test_internal_overhang(&f);
  test_terminus_errors(&f);
  test_right_end(&f);
  test_internal_site_like_terminus(&f);
  fixture_free(&f);
  test_genome_in_other_reference(logger);
  delete_logger(logger);
}
