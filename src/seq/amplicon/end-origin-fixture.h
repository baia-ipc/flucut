/* (c) 2026 Giorgio Gonnella */

/* The segment, the sites and the analyzer shared by the unit tests of the
   origin of the ends of a read (end-origin.h) */

#ifndef END_ORIGIN_FIXTURE_H
#define END_ORIGIN_FIXTURE_H

#include <stdbool.h>
#include <stddef.h>
#include "amplicon.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"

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
       SITE_12 = 200, SITE_13 = 680, SITE_RUN = 250, PRIMED_3 = 400,
       PRIMED_3_NEAR = INTERIOR - 15, PRIMED_3_BESIDE = 357,
       PRIMED_3_UNLIKE = 800 };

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

void random_seq(char *seq, size_t len, unsigned long state);
void terminus_like_site(char *interior, size_t at, size_t like,
    bool primer_first);
void fixture_init(fixture_t *f, Logger *logger);
void fixture_free(fixture_t *f);
const amplicon_t* run(fixture_t *f, const char *read);

#endif
