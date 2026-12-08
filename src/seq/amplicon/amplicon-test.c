/* (c) 2026 Giorgio Gonnella */

/*
   Unit tests of the analysis of a read (amplicon.h): the primers at the
   ends, the trimming policies, internal priming, the adapters, the
   classification against the references and the ends located from
   inside.
*/

#include <stdio.h>
#include <string.h>
#include "adapters.h"
#include "amplicon.h"
#include "amplicon-ends.h"
#include "amplicon-inner-ends-test.h"
#include "amplicon-keep-test.h"
#include "amplicon-references-test.h"
#include "amplicon-test-util.h"
#include "amplicon-test.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"
#include "scheme.h"
#include "sequtil.h"
#include "test.h"

/* the adapters at the ends without a primer (see amplicon.h) */
static void test_adapters(const scheme_t *sc, const char *body,
    const char *p12, const char *rc13) {
  /* native barcode NB01: the adapter at the start of a read, and the
     reverse complement of the bottom adapter at its end */
  const char *nb_start = "ATTGCTAAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT";
  const char *nb_end = "GGTGCTGAAGAAAGTTGTCGGTGTCTTTGTGTTAACCTTAGCAAT";
  amplicon_analyzer_t *a = amplicon_analyzer_new(sc, 0.2, TRIM_PRIMER,
      AMPLICON_DEFAULT_WINDOW);
  adapters_t *ad = adapters_new("nb", AMPLICON_DEFAULT_WINDOW, NULL);
  amplicon_analyzer_use_adapters(a, ad);
  char read[512], rc[512];
  /* a broken read: no primer at the start, the adapter is removed */
  snprintf(read, sizeof(read), "GGCAT%s%s%s", nb_start, body, rc13);
  check_keep(a, read, STRAND_PLUS, 1, body);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->adapter_start.found);
  test_assert(!r->adapter_end.found);
  /* a broken read of the other strand (the adapters at the same ends
     of the read): no primer at the end */
  char amp[256];
  snprintf(amp, sizeof(amp), "%s%s", body, rc13);
  test_rc(amp, rc);
  snprintf(read, sizeof(read), "%s%s%sGA", nb_start, rc, nb_end);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(r->strand == STRAND_MINUS);
  test_assert(!r->adapter_start.found);
  test_assert(r->adapter_end.found);
  test_eq_size(amplicon_kept_length(r), strlen(body));
  test_eq_long(r->keep_from, (long)(strlen(nb_start) + strlen(rc13)));
  /* a primer without its first 14 bases after the adapter: too short to
     be searched after a flank, removed next to the adapter */
  snprintf(read, sizeof(read), "%s%s%s%s", nb_start, p12 + 14, body, rc13);
  check_keep(a, read, STRAND_PLUS, 2, body);
  /* an adapter at the end, with no primer before it */
  snprintf(read, sizeof(read), "%s%s%sTTAG", p12, body, nb_end);
  check_keep(a, read, STRAND_PLUS, 1, body);
  /* no primer and no adapter: nothing is removed */
  check_keep(a, body, STRAND_NONE, 0, body);
  /* the primers found: the adapters are not searched */
  snprintf(read, sizeof(read), "%s%s%s%s%s", nb_start, p12, body, rc13,
           nb_end);
  check_keep(a, read, STRAND_PLUS, 2, body);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_assert(!r->adapter_start.found && !r->adapter_end.found);
  /* only adapters: nothing is kept */
  snprintf(read, sizeof(read), "%s%s", nb_start, nb_end);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_size(amplicon_kept_length(r), 0);
  adapters_delete(ad);
  amplicon_analyzer_delete(a);
}

void amplicon_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  /* the costs of the missing outer bases of a primer of 12 bases with
     errors 0.2 (two errors in the whole primer): one or two bases
     missing after a flank leave one error (cost 1), three or four
     none (cost 2); at the end of the read, up to six bases can overhang
     with one error, and the truncated primers can overhang as well */
  long skip[13], edge[13];
  const long exp_skip[13] = {0, 1, 1, 2, 2, -1, -1, -1, -1, -1, -1, -1, -1};
  const long exp_edge[13] = {0, 1, 1, 1, 1, 1, 1, 2, 2, -1, -1, -1, -1};
  amplicon_missing_costs(0.2, 12, 2, skip, edge);
  for (size_t q = 0; q <= 12; q++) {
    test_eq_long(skip[q], exp_skip[q]);
    test_eq_long(edge[q], exp_edge[q]);
  }
  /* the scheme with a tail at both ends */
  scheme_t *sc = scheme_new_builtin("mbt", logger);
  /* a body of 40 bases, which is not similar to the primers */
  const char *body = "GGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAA";
  const char *p12 = "ACGCGTGATCAGCAAAAGCAGG";          /* mbtuni-12 */
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";        /* rc mbtuni-13 */
  char read[256], rc[256];
  snprintf(read, sizeof(read), "%s%s%s", p12, body, rc13);

  /* the default: all the primer-derived bases are removed */
  amplicon_analyzer_t *a = amplicon_analyzer_new(sc, 0.2, TRIM_PRIMER,
      AMPLICON_DEFAULT_WINDOW);
  check_keep(a, read, STRAND_PLUS, 2, body);
  /* the same read, sequenced in the other orientation: the kept part is
     the reverse complement of the body, in the original orientation */
  reverse_complement(read, strlen(read), rc);
  rc[strlen(read)] = '\0';
  char rc_body[64];
  reverse_complement(body, strlen(body), rc_body);
  rc_body[strlen(body)] = '\0';
  check_keep(a, rc, STRAND_MINUS, 2, rc_body);
  /* a read which begins inside the left primer: what is left of the
     primer is still removed */
  snprintf(read, sizeof(read), "%s%s%s", p12 + 11, body, rc13);
  check_keep(a, read, STRAND_PLUS, 2, body);
  /* the left primer at both ends, at the end of the read
     reverse-complemented (two amplicons joined without a primer between
     them): both are removed (with the untailed Uni12 primer: the tailed
     ones share their tail, see amplicon_analyze()) */
  scheme_t *untailed = scheme_new_builtin(SCHEME_DEFAULT, logger);
  amplicon_analyzer_t *u = amplicon_analyzer_new(untailed, 0.2,
      TRIM_PRIMER, AMPLICON_DEFAULT_WINDOW);
  snprintf(read, sizeof(read), "AGCAAAAGCAGG%sCCTGCTTTTGCT", body);
  check_keep(u, read, STRAND_PLUS, 1, body);
  /* without references, five bases of a primer overhanging the read are
     not a primer; seven are */
  snprintf(read, sizeof(read), "AGCAAAAGCAGG%sCCTTG", body);
  const amplicon_t *o = amplicon_analyzer_run(u, read, strlen(read));
  test_assert(o->left.found && !o->right.found);
  snprintf(read, sizeof(read), "AGCAAAAGCAGG%sCCTTGTT", body);
  o = amplicon_analyzer_run(u, read, strlen(read));
  test_assert(o->left.found && o->right.found);
  amplicon_analyzer_delete(u);
  scheme_delete(untailed);
  /* a read without the right primer: only the left end is trimmed */
  snprintf(read, sizeof(read), "%s%s", p12, body);
  check_keep(a, read, STRAND_PLUS, 1, body);
  /* a read with no primer at all is not trimmed */
  check_keep(a, body, STRAND_NONE, 0, body);
  /* a primer dimer: nothing is left */
  snprintf(read, sizeof(read), "%s%s", p12, rc13);
  const amplicon_t *r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_size(amplicon_n_ends(r), 2);
  test_eq_size(amplicon_kept_length(r), 0);
  amplicon_analyzer_delete(a);
  r = NULL;

  /* TRIM_TERMINUS without references: no end can be classified as
     terminal, so every end is cut when unsure (the whole primer
     removed, as in TRIM_PRIMER); keeping the termini needs the
     references (see test_references) */
  a = amplicon_analyzer_new(sc, 0.2, TRIM_TERMINUS,
                            AMPLICON_DEFAULT_WINDOW);
  snprintf(read, sizeof(read), "%s%s%s", p12, body, rc13);
  check_keep(a, read, STRAND_PLUS, 2, body);
  /* a primer dimer: nothing is kept, also with this policy */
  snprintf(read, sizeof(read), "%s%s", p12, rc13);
  r = amplicon_analyzer_run(a, read, strlen(read));
  test_eq_size(amplicon_n_ends(r), 2);
  test_eq_size(amplicon_kept_length(r), 0);
  amplicon_analyzer_delete(a);
  scheme_delete(sc);

  /*
     Internal priming, with the default scheme: the untailed Uni12
     primer is only the twelve bases of the conserved terminus and can
     anneal inside a segment.
  */
  sc = scheme_new_builtin(SCHEME_DEFAULT, logger);
  a = amplicon_analyzer_new(sc, 0.1, TRIM_PRIMER,
                            AMPLICON_DEFAULT_WINDOW);
  const char *uni12 = "AGCAAAAGCAGG";
  /*
     A read started at an internal site looks like a read of a real
     amplicon: the primer is at its end, so its primer-derived bases are
     removed as well and never reach the consensus
  */
  snprintf(read, sizeof(read), "%s%s%s", uni12, body, rc13);
  check_keep(a, read, STRAND_PLUS, 2, body);

  /*
     A primer which matches deep inside a read is not the primer which
     started the amplicon: it is reported, and nothing is trimmed there
  */
  char middle[256];
  snprintf(middle, sizeof(middle), "%s%s%s%s%s", uni12, body, uni12, body,
           rc13);
  r = amplicon_analyzer_run(a, middle, strlen(middle));
  test_eq_size(amplicon_n_ends(r), 2);
  test_eq_size(r->n_internal, 1);
  test_assert(r->internal[0].at_left_end);
  test_eq(r->internal[0].start, (long)(strlen(uni12) + strlen(body)),
          long, "%ld");
  /* the template between the two end primers is kept whole, including
     the internal match */
  test_eq_size(amplicon_kept_length(r),
               strlen(body) * 2 + strlen(uni12));

  /*
     Without the window, a read whose only primer match is deep inside
     it would be trimmed there, removing real template. With the
     window, no end primer is found and the read is not trimmed.
  */
  char internal_only[512];
  snprintf(internal_only, sizeof(internal_only),
           "%s%s%s%s%s%s%s%s%s", body, body, body, body, uni12, body,
           body, body, body);
  check_keep(a, internal_only, STRAND_NONE, 0, internal_only);
  amplicon_analyzer_delete(a);

  /*
     A read which begins with flanking bases and then inside the primer
     (here without its first two bases), and has a primer-like sequence
     inside the window (the site of the HA of KF918483.1 at 1145-1157,
     edit distance 2 from Uni12): the truncated primer, outermost, is
     the primer of the left end, and the template is kept from after it
  */
  a = amplicon_analyzer_new(sc, 0.2, TRIM_PRIMER, AMPLICON_DEFAULT_WINDOW);
  char trunc[512];
  snprintf(trunc, sizeof(trunc), "TTGCA%s%sAGCAACGAGCAGG%s%s",
           uni12 + 2, body, body, rc13);
  r = amplicon_analyzer_run(a, trunc, strlen(trunc));
  test_eq(r->keep_from, (long)(5 + strlen(uni12) - 2), long, "%ld");
  /* without the truncated primer, the primer-like sequence would be
     taken: it is the only match of the whole primer */
  snprintf(trunc, sizeof(trunc), "TTGCAGG%sAGCAACGAGCAGG%s%s", body,
           body, rc13);
  r = amplicon_analyzer_run(a, trunc, strlen(trunc));
  test_eq(r->keep_from, (long)(7 + strlen(body) + 13), long, "%ld");
  /* the truncated primer is allowed one error less than its length
     allows: with one mismatch, it is still taken (its cost equals that
     of the primer-like sequence, and it is the outermost); with two, the
     primer-like sequence is taken */
  snprintf(trunc, sizeof(trunc), "TTGCACAAATGCAGG%sAGCAACGAGCAGG%s%s",
           body, body, rc13);
  r = amplicon_analyzer_run(a, trunc, strlen(trunc));
  test_eq(r->keep_from, 15, long, "%ld");
  snprintf(trunc, sizeof(trunc), "TTGCACAAATGCTGG%sAGCAACGAGCAGG%s%s",
           body, body, rc13);
  r = amplicon_analyzer_run(a, trunc, strlen(trunc));
  test_eq(r->keep_from, (long)(15 + strlen(body) + 13), long, "%ld");
  /* the primer of the right end without its last five bases, followed
     by flanking bases */
  snprintf(trunc, sizeof(trunc), "%s%s%.18sAAGTTC", uni12, body, rc13);
  check_keep(a, trunc, STRAND_PLUS, 2, body);
  amplicon_analyzer_delete(a);

  /* with a window wide enough, the same match is taken as the primer of
     the left end (which is why the window matters) */
  a = amplicon_analyzer_new(sc, 0.1, TRIM_PRIMER, 1000);
  r = amplicon_analyzer_run(a, internal_only, strlen(internal_only));
  test_eq_size(amplicon_n_ends(r), 1);
  test_eq(r->keep_from, (long)(4 * strlen(body) + strlen(uni12)), long,
          "%ld");
  amplicon_analyzer_delete(a);
  test_adapters(sc, body, p12, rc13);
  scheme_delete(sc);
  amplicon_references_test(logger);
  amplicon_keep_test(logger);
  amplicon_inner_ends_test(logger);
  delete_logger(logger);
}
