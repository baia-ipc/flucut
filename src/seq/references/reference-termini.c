/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdbool.h>
#include <string.h>
#include "edlib.h"
#include "edlib-iupac.h"
#include "primers.h"
#include "reference-termini.h"
#include "test.h"

/* the conserved termini, as they are at the start of the plus strand of
   a segment; those of its end are their reverse complements */
static const char *const left_termini[] = {PRIMERS_TERMINUS_12_R,
                                           PRIMERS_TERMINUS_B_9, NULL};
static const char *const right_termini[] = {PRIMERS_TERMINUS_13,
                                            PRIMERS_TERMINUS_B_10,
                                            PRIMERS_TERMINUS_B_10_T, NULL};
#define MAX_TERMINUS_LEN 16

/* the best match of the termini <termini> in <region> (length <n>): its
   first base (<at_start>: false) or its last one (<at_start>: true), the
   match nearest to the end of the record among the best ones; false if
   none has at most REFERENCE_TERMINI_MAX_ERRORS errors */
static bool best_terminus(const char *const *termini, const char *region,
    size_t n, bool at_start, long *pos) {
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  long best_errors = -1;
  size_t best_len = 0;
  for (const char *const *t = termini; *t != NULL; t++) {
    size_t len = strlen(*t);
    EdlibAlignResult r = edlibAlign(*t, (int)len, region, (int)n,
        edlibNewAlignConfig(REFERENCE_TERMINI_MAX_ERRORS, EDLIB_MODE_HW,
                            EDLIB_TASK_LOC, pairs, n_pairs));
    assert(r.status == EDLIB_STATUS_OK);
    long e = r.editDistance;
    if (e >= 0 && (best_errors < 0 || e < best_errors ||
                   (e == best_errors && len > best_len))) {
      best_errors = e;
      best_len = len;
      *pos = at_start ? r.endLocations[0] :
             r.startLocations[r.numLocations - 1];
    }
    edlibFreeAlignResult(r);
  }
  return best_errors >= 0;
}

void reference_termini_find(const char *seq, size_t len, long *first,
    long *last) {
  char rc[3][MAX_TERMINUS_LEN + 1];
  const char *right_termini_rc[4] = {rc[0], rc[1], rc[2], NULL};
  for (size_t i = 0; i < 3; i++) {
    size_t n = strlen(right_termini[i]);
    assert(n <= MAX_TERMINUS_LEN);
    primers_reverse_complement(right_termini[i], n, rc[i]);
    rc[i][n] = '\0';
  }
  size_t n = len < REFERENCE_TERMINI_REGION ? len :
             REFERENCE_TERMINI_REGION;
  long pos;
  *first = best_terminus(left_termini, seq, n, true, &pos) ? pos + 1 : 0;
  *last = (long)len - 1;
  if (best_terminus(right_termini_rc, seq + len - n, n, false, &pos))
    *last = (long)(len - n) + pos - 1;
}

void reference_termini_test(void) {
  long first, last;
  /* a complete segment of influenza A: the template lies between the
     12 and the 13 bases of the termini */
  const char *complete = "AGCAAAAGCAGGGTCAAAATGAAGGCAAACCTGCTGGTCCTGTTA"
                         "TGCGCACTTGCAGCTGCAGATGCAGACACAATGTGCCTTGTTTCTACT";
  reference_termini_find(complete, strlen(complete), &first, &last);
  test_eq_long(first, 12);
  test_eq_long(last, (long)strlen(complete) - 14);
  /* a record lacking its termini: the template is the whole record */
  const char *bare = "GTCAAAATGAAGGCAAACCTGCTGGTCCTGTTATGCGCACTTGCAG"
                     "CTGCAGATGCAGACACAATGTGCGGATCCAAATGGGTA";
  reference_termini_find(bare, strlen(bare), &first, &last);
  test_eq_long(first, 0);
  test_eq_long(last, (long)strlen(bare) - 1);
  /* a record lacking the first two bases of the 5' terminus */
  reference_termini_find(complete + 2, strlen(complete) - 2, &first,
                         &last);
  test_eq_long(first, 10);
}
