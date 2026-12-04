/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon.h"
#include "end-origin-test.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"
#include "sequtil.h"
#include "test.h"

#define UNI12 "AGCAAAAGCAGG"
#define RC_UNI12 "CCTGCTTTTGCT"
#define RC_UNI13 "CCTTGTTTCTACT"

/* the length of the segment of the tests, without its termini, the
   position in it of a site identical to the reverse complement of Uni12,
   that of the junction of a read with an internal deletion, and those of
   two sites of internal priming like the termini (see
   terminus_like_site()), at the 5' and at the 3' end of a read, and
   that of a site like Uni12 */
enum { INTERIOR = 900, SITE = 500, JUNCTION = 300, SITE_5 = 600,
       SITE_3 = 750, SITE_LIKE = 12, SITE_SAME = 5, SITE_ERRORS = 440,
       SITE_12 = 200, SITE_13 = 680, SITE_RUN = 250 };

/* Uni12 with one substitution, at SITE_12 */
#define UNI12_ERROR "AGCAAATGCAGG"

/* the reverse complement of Uni13 with two substitutions, at SITE_13 */
#define RC_UNI13_ERRORS "CCTAGTTTCAACT"

/* the reverse complement of Uni12 with a run of T one base longer, at
   SITE_RUN */
#define RC_UNI12_RUN "CCTGCTTTTTGCT"

/* the reverse complement of Uni12 with two substitutions */
#define RC_UNI12_ERRORS "CCTGGTTTAGCT"

typedef struct {
  char interior[INTERIOR + 1];
  char segment[INTERIOR + 64];
  fasta_record_t record;
  fasta_t fasta;
  reference_index_t *index;
  reference_set_t *refs;
  scheme_t *scheme;
  amplicon_analyzer_t *analyzer;
} fixture_t;

static void random_seq(char *seq, size_t len, unsigned long state) {
  for (size_t i = 0; i < len; i++) {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    seq[i] = "ACGT"[(state >> 33) & 3];
  }
  seq[len] = '\0';
}

/* the SITE_LIKE bases of <interior> from <at> made like those from
   <like>: the SITE_SAME of them farthest from the primer, which primes
   at the side <primer_first> (the first base, else the last), equal,
   and every other base of the rest differing */
static void terminus_like_site(char *interior, size_t at, size_t like,
    bool primer_first) {
  memcpy(interior + at, interior + like, SITE_LIKE);
  for (size_t i = 0; i < SITE_LIKE - SITE_SAME; i += 2) {
    size_t k = at + (primer_first ? i : SITE_LIKE - 1 - i);
    interior[k] = interior[k] == 'A' ? 'C' : 'A';
  }
}

/* a segment of influenza A, with its termini, whose interior has a site
   of the sequence of the Uni12 primer reverse-complemented, before the
   position JUNCTION eight bases like its last eight (three
   differences), two sites like its first and its last SITE_LIKE bases,
   and at SITE_ERRORS a site like the reverse complement of Uni12 with
   two errors, at SITE_12 a site like Uni12 with one, at SITE_13 one
   like the reverse complement of Uni13 with two, and at SITE_RUN one
   like the reverse complement of Uni12 with a longer run of one base */
static void fixture_init(fixture_t *f, Logger *logger) {
  random_seq(f->interior, INTERIOR, 11);
  memcpy(f->interior + SITE, RC_UNI12, strlen(RC_UNI12));
  memcpy(f->interior + SITE_12, UNI12_ERROR, strlen(UNI12_ERROR));
  memcpy(f->interior + SITE_ERRORS, RC_UNI12_ERRORS,
         strlen(RC_UNI12_ERRORS));
  memcpy(f->interior + SITE_13, RC_UNI13_ERRORS, strlen(RC_UNI13_ERRORS));
  memcpy(f->interior + SITE_RUN, RC_UNI12_RUN, strlen(RC_UNI12_RUN));
  memcpy(f->interior + JUNCTION - 8, f->interior + INTERIOR - 8, 8);
  for (size_t i = JUNCTION - 8; i < JUNCTION; i += 3)
    f->interior[i] = f->interior[i] == 'A' ? 'C' : 'A';
  terminus_like_site(f->interior, SITE_5, 0, true);
  terminus_like_site(f->interior, SITE_3 - SITE_LIKE, INTERIOR - SITE_LIKE,
                     false);
  snprintf(f->segment, sizeof(f->segment), "%s%s%s", UNI12, f->interior,
           RC_UNI13);
  f->record = (fasta_record_t){.name = NULL, .description = NULL,
                               .seq = f->segment,
                               .seq_len = strlen(f->segment)};
  f->fasta = (fasta_t){.records = &f->record, .n_records = 1};
  f->index = reference_index_new(&f->fasta);
  f->refs = reference_set_new(f->index, REFERENCE_DEFAULT_PROBE_LEN,
                              REFERENCE_DEFAULT_MAX_ERROR_RATE);
  f->scheme = scheme_new_builtin(SCHEME_DEFAULT_A, logger);
  f->analyzer = amplicon_analyzer_new(f->scheme, 0.2, TRIM_TERMINUS,
                                      AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(f->analyzer, f->refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
}

static void fixture_free(fixture_t *f) {
  amplicon_analyzer_delete(f->analyzer);
  scheme_delete(f->scheme);
  reference_set_delete(f->refs);
  reference_index_delete(f->index);
}

static const amplicon_t* run(fixture_t *f, const char *read) {
  return amplicon_analyzer_run(f->analyzer, read, strlen(read));
}

/* a primer-like site of the genome near the end of a read without a
   primer is not a primer when the read runs through it; a primer of the
   left end which primed the 3' end there is */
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
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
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
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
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
   close to the primer as to the genome, and primed there */
static void test_read_like_genome(fixture_t *f) {
  char read[INTERIOR + 128];
  size_t end = SITE_ERRORS + strlen(RC_UNI12_ERRORS);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end, f->interior);
  const amplicon_t *r = run(f, read);
  test_assert(!r->facing.found);
  read[strlen(UNI12) + SITE_ERRORS + 4] = RC_UNI12[4];
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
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
     of one base: the read does not tell them apart, and is primed */
  end = SITE_RUN + strlen(RC_UNI12_RUN);
  snprintf(read, sizeof(read), "%s%.*s", UNI12, (int)end, f->interior);
  r = run(f, read);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
}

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
   are inside the read */
static void test_internal_overhang(fixture_t *f) {
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.300s%.9s", UNI12, f->interior + 100,
           RC_UNI13);
  const amplicon_t *r = run(f, read);
  test_assert(!r->right.found);
  snprintf(read, sizeof(read), "%s%.300s%.10s", UNI12, f->interior + 100,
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

/* a primer-like site of the genome where the reference matched best by
   the probe differs from the read, but another reference of the segment
   has the read's bases: a read which runs on past the site has no primer
   there; a read which ends at the site is primed there */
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
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  amplicon_analyzer_delete(a);
  scheme_delete(scheme);
  reference_set_delete(refs);
  reference_index_delete(index);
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

void end_origin_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  fixture_t f;
  fixture_init(&f, logger);
  test_genome_site(&f);
  test_bases_after_site(&f);
  test_read_like_genome(&f);
  test_bases_before_site_5(&f);
  test_short_overhang(&f);
  test_internal_overhang(&f);
  test_terminus_errors(&f);
  test_right_end(&f);
  test_junction_next_to_primer(&f);
  test_long_flank_next_to_primer(&f);
  test_internal_site_like_terminus(&f);
  test_terminus_beside_primer(&f);
  test_genome_further_on(&f);
  fixture_free(&f);
  test_genome_in_other_reference(logger);
  delete_logger(logger);
}
