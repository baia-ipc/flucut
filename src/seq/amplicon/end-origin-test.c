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
   and that of the junction of a read with an internal deletion */
enum { INTERIOR = 900, SITE = 500, JUNCTION = 300 };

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

/* a segment of influenza A, with its termini, whose interior has a site
   of the sequence of the Uni12 primer reverse-complemented, and before
   the position JUNCTION eight bases like its last eight (three
   differences) */
static void fixture_init(fixture_t *f, Logger *logger) {
  random_seq(f->interior, INTERIOR, 11);
  memcpy(f->interior + SITE, RC_UNI12, strlen(RC_UNI12));
  memcpy(f->interior + JUNCTION - 8, f->interior + INTERIOR - 8, 8);
  for (size_t i = JUNCTION - 8; i < JUNCTION; i += 3)
    f->interior[i] = f->interior[i] == 'A' ? 'C' : 'A';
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
   but the end is terminal, and the read is cut at its junction; not so
   if the rest of the probe differs from the place found */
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
  /* with three differences in the rest of the probe as well, the place
     found is that of a sample differing from the reference: internal */
  for (size_t i = 12 + JUNCTION - 20; i < 12 + JUNCTION - 8; i += 4)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  r = run(f, read);
  test_assert(r->right.found && r->right.ref.mapped);
  test_assert(r->right.origin == ORIGIN_INTERNAL);
}

void end_origin_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  fixture_t f;
  fixture_init(&f, logger);
  test_genome_site(&f);
  test_short_overhang(&f);
  test_right_end(&f);
  test_junction_next_to_primer(&f);
  fixture_free(&f);
  delete_logger(logger);
}
