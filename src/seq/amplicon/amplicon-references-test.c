/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "amplicon-ends.h"
#include "amplicon-references-test.h"
#include "amplicon-test-util.h"
#include "amplicon.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "scheme.h"
#include "sequtil.h"
#include "test.h"

/*
   A primer of the left end which primed the 3' end of the amplicon, on
   the other strand: the read of the segment of test_references()
   (<segment>, <interior>) ends with the reverse complement of the Uni12
   primer, 187 bases into the segment, where the genome beside the primer
   is its 3' end (CCTG), then at the terminus. The primer
   is removed whole, and its probe classified as that of a right end;
   with the primer of the right end there, it is not looked at. The
   primer at the 3' end differs from the template in its 5' half, as an
   annealed primer does, here by one base: the orientation of the read
   is then that of the primer without errors at its left end (with the
   same errors at both ends, the read is taken as it is)
*/
static void test_facing(amplicon_analyzer_t *a, const char *segment,
    const char *interior) {
  const char *uni12 = "AGCAAAAGCAGG", *rc12 = "CCTGCTATTGCT";
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";
  char read[512], rc[512], expected[512];
  snprintf(read, sizeof(read), "%s%.187s%s", uni12, interior, rc12);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->strand == STRAND_PLUS);
  test_assert(!r->right.found);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  test_assert(r->facing.ref.reverse);
  test_eq_long(r->facing.ref.ref_start, (long)strlen(uni12) + 186);
  snprintf(expected, sizeof(expected), "%s%.187s", uni12, interior);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), expected);
  /* the same read in the other orientation */
  test_rc(read, rc);
  r = amplicon_analyzer_run(a, rc, strlen(rc));
  test_assert(r->strand == STRAND_MINUS);
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  test_eq_long(r->facing.ref.ref_start, (long)strlen(uni12) + 186);
  test_eq_size(amplicon_kept_length(r), strlen(expected));
  /* at the terminus: terminal, and the primer still removed whole (the
     segment without its Uni13 terminus is kept) */
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc12);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_TERMINAL);
  snprintf(expected, sizeof(expected), "%.*s", (int)strlen(segment) - 13,
           segment);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), expected);
  /* the match with one error followed by a few bases which end the
     read: a primer */
  snprintf(read, sizeof(read), "%s%.187s%s%s", uni12, interior, rc12,
           "TTG");
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  /* the whole primer without errors followed by bases (an adapter, a
     tail): a primer */
  snprintf(read, sizeof(read), "%s%.187s%s%s", uni12, interior,
           "CCTGCTTTTGCT", "ACGTACGTAC");
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->facing.found);
  test_assert(r->facing.origin == ORIGIN_INTERNAL);
  /* the primer of the right end at the right end: no facing primer */
  snprintf(read, sizeof(read), "%s%.90s%s", uni12, interior, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->right.found);
  test_assert(r->right.origin == ORIGIN_INTERNAL);
  test_assert(!r->facing.found);
}

/*
   The classification of the ends against the references, with the
   default scheme and policy: the conserved termini of the reads of a
   normal amplicon are kept, the primer of an internally primed read is
   removed whole.
*/
void amplicon_references_test(Logger *logger) {
  /* the interior of a segment (not similar to the primers) */
  const char *interior =
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG"
    "CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC"
    "TGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC"
    "GCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAA"
    "CTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT";
  const char *uni12 = "AGCAAAAGCAGG";
  const char *end13 = "CCTTGTTTCTACT";                /* rc of Uni13 */
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";       /* rc mbtuni-13 */
  /* the segment: the conserved termini and the interior */
  char segment[512];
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
  char read[512], rc[512], expected[512], rc_expected[512];

  /* a normal amplicon: both ends terminal, the termini are kept and
     only the tail of the Uni13 primer is removed */
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.origin == ORIGIN_TERMINAL);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_eq_long(r->left.ref.ref_start, (long)strlen(uni12));
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), segment);

  /* internal priming: the Uni12 primer started the amplicon 150 bases
     into the segment; its bases are not the template there and are
     removed, the rest of the read is kept */
  const char *site = interior + 150;
  snprintf(read, sizeof(read), "%s%s%s", uni12, site, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->strand == STRAND_PLUS);
  test_assert(r->left.origin == ORIGIN_INTERNAL);
  test_assert(r->right.origin == ORIGIN_TERMINAL);
  test_eq_long(r->left.ref.ref_start, (long)strlen(uni12) + 150);
  snprintf(expected, sizeof(expected), "%s%s", site, end13);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), expected);

  /* the same read sequenced in the other orientation: the primer is at
     the end of the original read, and is removed there */
  test_rc(read, rc);
  test_rc(expected, rc_expected);
  r = amplicon_analyzer_run(a, rc, strlen(rc));
  test_assert(r->strand == STRAND_MINUS);
  test_assert(r->left.origin == ORIGIN_INTERNAL);
  test_eq_mem(rc + r->keep_from, amplicon_kept_length(r), rc_expected);

  /* a read starting at an interior site without the right primer (a
     partial read) is classified all the same */
  snprintf(read, sizeof(read), "%s%.100s", uni12, site);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_size(amplicon_n_ends(r), 1);
  test_assert(r->left.origin == ORIGIN_INTERNAL);
  snprintf(expected, sizeof(expected), "%.100s", site);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), expected);

  /* a template absent from the references: not classified (unknown), so
     cut when unsure (the whole primer removed) */
  snprintf(read, sizeof(read), "%s%s", uni12,
           "GGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAA");
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.found);
  test_assert(r->left.origin == ORIGIN_UNKNOWN);
  test_assert(!r->left.ref.mapped);
  test_eq_long(r->keep_from, (long)strlen(uni12));

  /* a primer dimer: no probe to locate */
  snprintf(read, sizeof(read), "%s%s", uni12, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.origin == ORIGIN_UNKNOWN);
  test_assert(r->right.origin == ORIGIN_UNKNOWN);
  test_facing(a, segment, interior);
  amplicon_analyzer_delete(a);

  /* with the default policy, every primer is removed: the internally
     primed read loses its primer with or without the classification,
     which is still reported */
  a = amplicon_analyzer_new(sc, 0.1, AMPLICON_DEFAULT_POLICY,
                            AMPLICON_DEFAULT_WINDOW);
  amplicon_analyzer_use_references(a, refs,
                                   REFERENCE_DEFAULT_TERMINAL_WINDOW);
  snprintf(read, sizeof(read), "%s%s%s", uni12, site, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.origin == ORIGIN_INTERNAL);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), site);
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.origin == ORIGIN_TERMINAL);
  test_eq_mem(read + r->keep_from, amplicon_kept_length(r), interior);
  amplicon_analyzer_delete(a);

  /* TRIM_TERMINUS without the references: the internally primed end is
     unknown (no classification) and cut when unsure, so its primer is
     removed and the artefact cannot reach the consensus */
  a = amplicon_analyzer_new(sc, 0.1, TRIM_TERMINUS,
                            AMPLICON_DEFAULT_WINDOW);
  snprintf(read, sizeof(read), "%s%s%s", uni12, site, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->left.origin == ORIGIN_UNKNOWN);
  test_eq_long(r->keep_from, (long)strlen(uni12));
  amplicon_analyzer_delete(a);
  scheme_delete(sc);
  reference_set_delete(refs);
  reference_index_delete(index);
}
