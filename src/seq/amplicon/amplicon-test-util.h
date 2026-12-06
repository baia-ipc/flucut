/* (c) 2026 Giorgio Gonnella */

/* Helpers of the tests of the analysis of a read (amplicon-test.c,
   amplicon-references-test.c, amplicon-inner-ends-test.c) */

#ifndef AMPLICON_TEST_UTIL_H
#define AMPLICON_TEST_UTIL_H

#include <string.h>
#include "amplicon.h"
#include "sequtil.h"
#include "test.h"

/* analyze a read and check the kept part */
static inline void check_keep(amplicon_analyzer_t *a, const char *read,
    strand_t strand, size_t n_ends, const char *kept) {
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->strand == strand);
  test_eq_size(amplicon_n_ends(r), n_ends);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), kept);
}

/* the reverse complement of <seq> into <dest> (0-terminated) */
static inline void test_rc(const char *seq, char *dest) {
  size_t len = strlen(seq);
  reverse_complement(seq, len, dest);
  dest[len] = '\0';
}

#endif
