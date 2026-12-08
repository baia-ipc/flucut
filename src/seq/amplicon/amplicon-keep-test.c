/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon-keep-test.h"
#include "amplicon-test-util.h"
#include "amplicon.h"
#include "fasta.h"
#include "reference.h"
#include "scheme.h"
#include "test.h"

/* the part of <read> kept with the settings <keep> must be <expected> */
static void test_kept(amplicon_analyzer_t *a, keep_settings_t keep,
    const char *read, const char *expected) {
  amplicon_analyzer_set_keep(a, keep);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), expected);
}

/*
   The four combinations of --internal-primers and --tails, on a read of
   a normal amplicon (terminal ends, the Uni13 primer with its tail at the
   right end, bases outside the Uni12 primer at the left end) and on a
   read of an internally primed amplicon (Uni12 at an interior position)
*/
void amplicon_keep_test(Logger *logger) {
  const char *interior =
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG"
    "CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC"
    "TGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC"
    "GCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAA"
    "CTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT";
  const char *uni12 = "AGCAAAAGCAGG";
  const char *end13 = "CCTTGTTTCTACT";                /* rc of Uni13 */
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";       /* rc mbtuni-13 */
  const char *outside = "TTGACCTT";
  char segment[512], read[512], expected[512];
  snprintf(segment, sizeof(segment), "%s%s%s", uni12, interior, end13);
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
  keep_settings_t remove_all = {false, false}, internal = {true, false},
                  tails = {false, true}, keep_all = {true, true};

  /* a normal amplicon: the terminus is kept in all cases, the tail and
     the bases outside the primers only with --tails keep */
  snprintf(read, sizeof(read), "%s%s%s%s", outside, uni12, interior, rc13);
  test_kept(a, remove_all, read, segment);
  test_kept(a, internal, read, segment);
  test_kept(a, tails, read, read);
  test_kept(a, keep_all, read, read);

  /* internal priming: the Uni12 primer at 150 bases into the segment;
     with --internal-primers remove its whole primer is removed (with
     the bases outside it, whatever --tails says); with keep, its
     conserved terminus stays, and what lies outside it with --tails keep */
  const char *site = interior + 150;
  snprintf(read, sizeof(read), "%s%s%s%s", outside, uni12, site, rc13);
  snprintf(expected, sizeof(expected), "%s%s", site, end13);
  test_kept(a, remove_all, read, expected);
  snprintf(expected, sizeof(expected), "%s%s", site, rc13);
  test_kept(a, tails, read, expected);
  snprintf(expected, sizeof(expected), "%s%s%s", uni12, site, end13);
  test_kept(a, internal, read, expected);
  test_kept(a, keep_all, read, read);
  amplicon_analyzer_delete(a);

  /* without references no end is classified: every primer is removed
     whole, whatever the settings (the options do not allow keep then) */
  a = amplicon_analyzer_new(sc, 0.1, TRIM_PRIMER, AMPLICON_DEFAULT_WINDOW);
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  test_kept(a, keep_all, read, interior);
  amplicon_analyzer_delete(a);
  scheme_delete(sc);
  reference_set_delete(refs);
  reference_index_delete(index);
}
