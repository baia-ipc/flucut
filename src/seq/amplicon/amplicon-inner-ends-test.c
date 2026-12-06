/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon-ends.h"
#include "amplicon-inner-ends-test.h"
#include "amplicon-test-util.h"
#include "amplicon.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "scheme.h"
#include "sequtil.h"
#include "test.h"

/* a deterministic pseudo-random sequence of <len> bases into <seq> */
static void test_random_seq(char *seq, size_t len, unsigned long state) {
  for (size_t i = 0; i < len; i++) {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    seq[i] = "ACGT"[(state >> 33) & 3];
  }
  seq[len] = '\0';
}

/*
   The ends located from inside the read: a sample whose first bases
   after the Uni12 primer differ from the reference, so that the probe
   of the left end does not map
*/
void amplicon_inner_ends_test(Logger *logger) {
  enum { INTERIOR = 900 };
  const char *uni12 = "AGCAAAAGCAGG";
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";       /* rc mbtuni-13 */
  char interior[INTERIOR + 1], sample[INTERIOR + 1], segment[1024];
  test_random_seq(interior, INTERIOR, 7);
  /* after 66 bases, the 3' end of Uni13 (reverse-complemented): a place
     the primer of the right end can prime */
  memcpy(interior + 66, "CCTT", 4);
  memcpy(sample, interior, INTERIOR + 1);
  for (size_t i = 0; i < 32; i += 4)
    sample[i] = sample[i] == 'A' ? 'C' : 'A';
  snprintf(segment, sizeof(segment), "%s%sCCTTGTTTCTACT", uni12, interior);
  fasta_record_t record = {.name = NULL, .description = NULL,
                           .seq = segment, .seq_len = strlen(segment)};
  fasta_t fa = {.records = &record, .n_records = 1};
  reference_index_t *index = reference_index_new(&fa);
  reference_set_t *refs = reference_set_new(index,
      REFERENCE_DEFAULT_PROBE_LEN, REFERENCE_DEFAULT_MAX_ERROR_RATE);
  scheme_t *sc = scheme_new_builtin(SCHEME_DEFAULT, logger);
  amplicon_analyzer_t *a = amplicon_analyzer_new(sc, 0.1, TRIM_TERMINUS,
      AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(a, refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
  char read[1024];

  /* a complete amplicon: the left end is not located by its probe; it
     is by a probe further inside, at the terminus: the end is terminal,
     and its primer is removed whole, as at an end not located (its
     terminus is not kept) */
  snprintf(read, sizeof(read), "%s%s%s", uni12, sample, rc13);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && !r->left.ref.mapped);
  test_assert(r->left.origin == ORIGIN_TERMINAL);
  test_eq_long(r->keep_from, 12);
  test_assert(r->left.inner.mapped);
  test_eq_long(r->left.inner.ref_start, 12);
  test_assert(amplicon_end_position(&r->right) == &r->right.ref);
  test_assert(!r->junction.found);

  /* an internal deletion with a left flank of 50 bases: the probe which
     is located is of the right flank, beyond the junction; the bases
     skipped do not continue the reference there, and agree with it at
     the terminus: the end is at the terminus, and the junction is found */
  snprintf(read, sizeof(read), "%s%.50s%s%s", uni12, sample, sample + 600,
           rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(!r->left.ref.mapped && r->left.inner.mapped);
  test_eq_long(r->left.inner.ref_start, 12);
  test_assert(r->junction.found);
  test_assert(r->junction.left_to >= 60 && r->junction.left_to <= 64);
  test_eq_long(r->junction.right_from - r->junction.left_to, 550);

  /* a fragment without primers, with an internal deletion: both ends
     are located from inside */
  snprintf(read, sizeof(read), "%.200s%.200s", sample + 100, sample + 700);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_size(amplicon_n_ends(r), 0);
  test_assert(r->left.inner.mapped && r->right.inner.mapped);
  test_eq_long(r->left.inner.ref_start, 112);
  test_eq_long(r->right.inner.ref_start, 911);
  test_assert(r->junction.found);
  /* (bases which fit both flanks are given to the right one) */
  test_assert(r->junction.left_to >= 308 && r->junction.left_to <= 312);
  test_eq_long(r->junction.right_from - r->junction.left_to, 400);

  /* a short amplicon primed inside the segment near its start, of a
     sample which differs from the reference in every fourth base: no
     probe is located, the template is too short for an anchor; the left
     end is at the terminus, the right one where the template ends: it
     is internal */
  char diverged[INTERIOR + 1];
  memcpy(diverged, interior, INTERIOR + 1);
  for (size_t i = 0; i < 66; i += 4)
    diverged[i] = diverged[i] == 'A' ? 'C' : 'A';
  snprintf(read, sizeof(read), "%s%.66s%s", uni12, diverged, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && !r->left.ref.mapped);
  test_assert(r->right.found && !r->right.ref.mapped);
  test_assert(r->left.inner.mapped && r->right.inner.mapped);
  test_eq_long(r->left.inner.ref_start, 12);
  test_assert(r->left.origin == ORIGIN_TERMINAL);
  test_assert(r->right.origin == ORIGIN_INTERNAL);

  amplicon_analyzer_delete(a);
  scheme_delete(sc);
  reference_set_delete(refs);
  reference_index_delete(index);
}
