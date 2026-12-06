/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon.h"
#include "amplicon-anchor-test.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"
#include "test.h"

#define UNI12 "AGCAAAAGCAGG"
#define RC_UNI13 "CCTTGTTTCTACT"

/* the segment without its termini; the bases at each end of a read in
   which the sample differs from the reference (more than the probes
   read from the end inwards can reach); the bases of the reference
   after them in the first read (four pieces), and its unrelated bases
   after these, up to the length of the segment */
enum { INTERIOR = 900, DIFFERENT = 144, SHARED = 128,
       UNRELATED = INTERIOR - 2 * DIFFERENT - SHARED };

static void random_seq(char *seq, size_t len, unsigned long state) {
  for (size_t i = 0; i < len; i++) {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    seq[i] = "ACGT"[(state >> 33) & 3];
  }
  seq[len] = '\0';
}

/* every fourth base of <seq> from <from>, for <n> bases, changed: too
   many errors for a probe searched alone, few enough for one searched
   where an anchor puts it */
static void diverge(char *seq, size_t from, size_t n) {
  for (size_t i = from; i < from + n; i += 4)
    seq[i] = seq[i] == 'A' ? 'C' : 'A';
}

/*
   Reads with both primers, neither of whose ends is located by its
   probes, anchored by the pieces of the template which agree with the
   reference. The first one is as long as the segment and has its
   termini, but only four pieces of the reference, the rest unrelated
   (as a read of another subtype, which shares the conserved parts of
   the segment with the reference): four pieces agree, fewer than
   REFERENCE_ANCHOR_MIN_SHARE of them, so it is not anchored, and it is
   too long to be placed by its two end probes alone: neither end is
   located. The second one is the whole segment: both
   ends are found where the anchor puts them, and are located. The third
   one has only the first and last bases of the segment, around unrelated
   bases (a whole segment of another subtype, with the conserved termini):
   it is not anchored, and is too long to be placed by its two end probes
   alone, which would put it at the two termini.
*/
void amplicon_anchor_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  char interior[INTERIOR + 1];
  random_seq(interior, INTERIOR, 11);
  char segment[INTERIOR + 64];
  snprintf(segment, sizeof(segment), "%s%s%s", UNI12, interior, RC_UNI13);
  fasta_record_t record = {.name = NULL,
      .description = "A/x/1/2000(H1N1) segment 4", .seq = segment,
      .seq_len = strlen(segment)};
  fasta_t fasta = {.records = &record, .n_records = 1};
  reference_index_t *index = reference_index_new(&fasta);
  reference_set_t *refs = reference_set_new(index,
      REFERENCE_DEFAULT_PROBE_LEN, REFERENCE_DEFAULT_MAX_ERROR_RATE);
  scheme_t *scheme = scheme_new_builtin(SCHEME_DEFAULT_A, logger);
  amplicon_analyzer_t *a = amplicon_analyzer_new(scheme, 0.2,
      TRIM_TERMINUS, AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(a, refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
  char sample[INTERIOR + 1], unrelated[UNRELATED + 1];
  memcpy(sample, interior, INTERIOR + 1);
  diverge(sample, 0, DIFFERENT);
  diverge(sample, INTERIOR - DIFFERENT, DIFFERENT);
  random_seq(unrelated, UNRELATED, 23);
  char read[INTERIOR + 128];

  snprintf(read, sizeof(read), "%s%.*s%s%s%s", UNI12, DIFFERENT + SHARED,
           sample, unrelated, sample + INTERIOR - DIFFERENT, RC_UNI13);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && !r->left.ref.mapped);
  test_assert(r->right.found && !r->right.ref.mapped);
  test_assert(!r->left.inner.mapped && !r->right.inner.mapped);

  snprintf(read, sizeof(read), "%s%s%s", UNI12, sample, RC_UNI13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && !r->left.ref.mapped);
  test_assert(r->right.found && !r->right.ref.mapped);
  test_assert(r->left.inner.mapped && r->right.inner.mapped);
  test_eq_long(r->left.inner.ref_start, 12);
  test_eq_long(r->right.inner.ref_start, 12 + INTERIOR - 1);

  enum { END = REFERENCE_DEFAULT_PROBE_LEN };
  char body[INTERIOR - 2 * END + 1];
  random_seq(body, INTERIOR - 2 * END, 31);
  snprintf(read, sizeof(read), "%s%.*s%s%s%s", UNI12, END, sample, body,
           sample + INTERIOR - END, RC_UNI13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && !r->left.ref.mapped);
  test_assert(r->right.found && !r->right.ref.mapped);
  test_assert(!r->left.inner.mapped && !r->right.inner.mapped);

  amplicon_analyzer_delete(a);
  scheme_delete(scheme);
  reference_set_delete(refs);
  reference_index_delete(index);
  delete_logger(logger);
}
