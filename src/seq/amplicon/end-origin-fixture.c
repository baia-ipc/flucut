/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "end-origin-fixture.h"
#include "sequtil.h"

/* <len> pseudo-random bases of ACGT in <seq>, from the seed <state> */
void random_seq(char *seq, size_t len, unsigned long state) {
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
void terminus_like_site(char *interior, size_t at, size_t like,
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
void fixture_init(fixture_t *f, Logger *logger) {
  random_seq(f->interior, INTERIOR, 11);
  /* the 3' end of Uni13 (reverse-complemented) after PRIMED_3,
     PRIMED_3_NEAR and PRIMED_3_BESIDE bases: places the primer of the
     right end can prime */
  memcpy(f->interior + PRIMED_3, "CCTT", 4);
  memcpy(f->interior + PRIMED_3_NEAR, "CCTT", 4);
  memcpy(f->interior + PRIMED_3_BESIDE, "CCTT", 4);
  /* after PRIMED_3_UNLIKE bases, a place the primer of the right end can
     prime (3 of the 4 bases of its 3' end) whose genome is not like the
     terminus, after the last 5 bases of the template but one */
  memcpy(f->interior + PRIMED_3_UNLIKE, "CCTACAAA", 8);
  memcpy(f->interior + PRIMED_3_UNLIKE - 5, f->interior + INTERIOR - 5, 5);
  f->interior[PRIMED_3_UNLIKE - 3] =
      f->interior[PRIMED_3_UNLIKE - 3] == 'A' ? 'C' : 'A';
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

/* free what fixture_init() made */
void fixture_free(fixture_t *f) {
  amplicon_analyzer_delete(f->analyzer);
  scheme_delete(f->scheme);
  reference_set_delete(f->refs);
  reference_index_delete(f->index);
}

/* the analysis of <read> by the analyzer of the fixture */
const amplicon_t* run(fixture_t *f, const char *read) {
  return amplicon_analyzer_run(f->analyzer, read, strlen(read));
}
