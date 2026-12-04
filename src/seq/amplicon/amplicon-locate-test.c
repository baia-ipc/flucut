/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon.h"
#include "amplicon-locate-test.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"
#include "test.h"

#define UNI12 "AGCAAAAGCAGG"
#define RC_UNI13 "CCTTGTTTCTACT"
#define RC_MBTUNI13 "CCTTGTTTCTACTGATCACGCGT"

/* the length of the segment without its termini, the stretch at each
   side in which its two references differ from the sample, and the
   flanks of a read with an internal deletion */
enum { INTERIOR = 900, DIFFERENT = 40, LEFT_FLANK = 300,
       RIGHT_FLANK = 200 };

static void random_seq(char *seq, size_t len, unsigned long state) {
  for (size_t i = 0; i < len; i++) {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    seq[i] = "ACGT"[(state >> 33) & 3];
  }
  seq[len] = '\0';
}

/* every fourth base of <seq> from <from>, for <n> bases, changed */
static void diverge(char *seq, size_t from, size_t n) {
  for (size_t i = from; i < from + n; i += 4)
    seq[i] = seq[i] == 'A' ? 'C' : 'A';
}

/*
   A sample as close to two references of its segment, of two subtypes,
   both kept for it (see auto_settings_decide_references()): one is
   identical to it except at the end of the segment, the other except at
   its start. The left end of a read is located on the first, its right
   end on the second; a read lacking 400 bases between two terminal ends
   is a read with an internal deletion all the same, and its junction is
   found.
*/
void amplicon_locate_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  char sample[INTERIOR + 1], first[INTERIOR + 1], second[INTERIOR + 1];
  random_seq(sample, INTERIOR, 5);
  memcpy(first, sample, INTERIOR + 1);
  diverge(first, INTERIOR - DIFFERENT, DIFFERENT);
  memcpy(second, sample, INTERIOR + 1);
  diverge(second, 0, DIFFERENT);
  char seqs[2][INTERIOR + 64];
  snprintf(seqs[0], sizeof(seqs[0]), "%s%s%s", UNI12, first, RC_UNI13);
  snprintf(seqs[1], sizeof(seqs[1]), "%s%s%s", UNI12, second, RC_UNI13);
  fasta_record_t records[2] = {
      {.name = NULL, .description = "A/x/1/2000(H1N1) segment 4",
       .seq = seqs[0], .seq_len = strlen(seqs[0])},
      {.name = NULL, .description = "A/y/2/2001(H3N2) segment 4",
       .seq = seqs[1], .seq_len = strlen(seqs[1])}};
  fasta_t fasta = {.records = records, .n_records = 2};
  reference_index_t *index = reference_index_new(&fasta);
  reference_set_t *refs = reference_set_new(index,
      REFERENCE_DEFAULT_PROBE_LEN, REFERENCE_DEFAULT_MAX_ERROR_RATE);
  scheme_t *scheme = scheme_new_builtin(SCHEME_DEFAULT_A, logger);
  amplicon_analyzer_t *a = amplicon_analyzer_new(scheme, 0.2,
      TRIM_TERMINUS, AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(a, refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
  char read[INTERIOR + 128];
  snprintf(read, sizeof(read), "%s%.*s%s%s", UNI12, LEFT_FLANK, sample,
           sample + INTERIOR - RIGHT_FLANK, RC_MBTUNI13);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found && r->right.found);
  test_assert(r->left.origin == ORIGIN_TERMINAL &&
              r->right.origin == ORIGIN_TERMINAL);
  /* (the right end is given on the reference of the left one) */
  test_assert(r->left.ref.mapped && r->left.ref.ref_index == 0);
  test_assert(r->right.ref.mapped && r->right.ref.ref_index == 0);
  test_assert(r->junction.found);
  test_eq_long(r->junction.right_from - r->junction.left_to,
               INTERIOR - LEFT_FLANK - RIGHT_FLANK);
  amplicon_analyzer_delete(a);
  scheme_delete(scheme);
  reference_set_delete(refs);
  reference_index_delete(index);
  delete_logger(logger);
}
