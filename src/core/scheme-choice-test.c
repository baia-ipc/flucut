/* (c) 2026 Giorgio Gonnella */

#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "primers.h"
#include "scheme-choice-test.h"
#include "scheme-choice-text.h"
#include "scheme-choice.h"
#include "sequtil.h"
#include "test.h"

/* the index of the scheme <name> among those of <c> */
static size_t scheme_index(const scheme_choice_t *c, const char *name) {
  for (size_t k = 0; k < c->n_schemes; k++)
    if (strcmp(c->scheme[k], name) == 0)
      return k;
  return SIZE_MAX;
}

/* set the counts of the end <e> of <c>: <termini> and those of the tail
   of the scheme <a> and of the scheme <b> (NULL: none) */
static void set_counts(scheme_choice_t *c, size_t e, size_t termini,
    const char *a, size_t count_a, const char *b, size_t count_b) {
  scheme_end_counts_t *end = c->ends + e;
  end->termini = termini;
  memset(end->count, 0, sizeof(end->count));
  end->count[c->scheme_tail[scheme_index(c, a)][e]] = count_a;
  if (b != NULL)
    end->count[c->scheme_tail[scheme_index(c, b)][e]] = count_b;
}

/* a read of an amplicon of the primers <left> and <right> (as ordered):
   <flank>, the left primer, <template>, the reverse complement of the
   right primer, <flank> */
static char* test_read(const char *flank, const char *left,
    const char *template, const char *right) {
  size_t len = 2 * strlen(flank) + strlen(left) + strlen(template) +
               strlen(right);
  char *r;
  XMALLOC(r, len + 1);
  char *rc_right;
  XMALLOC(rc_right, strlen(right) + 1);
  reverse_complement(right, strlen(right), rc_right);
  rc_right[strlen(right)] = '\0';
  snprintf(r, len + 1, "%s%s%s%s%s", flank, left, template, rc_right,
           flank);
  free(rc_right);
  return r;
}

void scheme_choice_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_choice_t c;
  options_t opts;
  memset(&opts, 0, sizeof(opts));
  opts.scheme = OPTIONS_SCHEME_AUTO;
  opts.virus = VIRUS_SET_B;
  scheme_choice_init(&c, &opts);
  test_assert(!c.automatic);
  test_eq_str(scheme_choice_initial(&opts), SCHEME_DEFAULT_B);
  opts.virus = VIRUS_SET_BOTH;
  scheme_choice_init(&c, &opts);
  test_assert(c.automatic && c.pending);
  test_eq_str(scheme_choice_initial(&opts), SCHEME_DEFAULT_BOTH);
  opts.scheme = "opti";
  test_eq_str(scheme_choice_initial(&opts), "opti");
  /* the schemes of influenza A and their tails */
  scheme_choice_collect_schemes(&c, logger);
  size_t def = scheme_index(&c, SCHEME_DEFAULT_A),
         mbt = scheme_index(&c, "mbt"), uni = scheme_index(&c, "uni"),
         opti = scheme_index(&c, "opti"), inf = scheme_index(&c, "uni-inf");
  test_assert(def != SIZE_MAX && mbt != SIZE_MAX && uni != SIZE_MAX &&
              opti != SIZE_MAX && inf != SIZE_MAX);
  test_eq_size(scheme_index(&c, SCHEME_DEFAULT_B), SIZE_MAX);
  test_eq_size(c.scheme_tail[def][0], SCHEME_CHOICE_NO_TAIL);
  test_eq_size(c.scheme_tail[uni][0], SCHEME_CHOICE_NO_TAIL);
  test_eq_size(c.scheme_tail[uni][1], SCHEME_CHOICE_NO_TAIL);
  test_eq_size(c.scheme_tail[def][1], c.scheme_tail[mbt][1]);
  size_t t = c.scheme_tail[opti][0];
  test_eq_mem(c.ends[0].tail[t], c.ends[0].tail_len[t], PRIMERS_OPTI_TAIL);
  t = c.scheme_tail[inf][1];
  test_eq_mem(c.ends[1].tail[t], c.ends[1].tail_len[t],
              PRIMERS_INF_TAIL_RIGHT);
  /* the mbt tail overlaps the terminus by two bases: the tail is what
     lies in front of the terminus */
  t = c.scheme_tail[mbt][0];
  test_eq_mem(c.ends[0].tail[t], c.ends[0].tail_len[t], "ACGCGTGATC");
  /* the decision: a tail at both ends */
  set_counts(&c, 0, 1990, "opti", 1930, "uni-inf", 2);
  set_counts(&c, 1, 1980, "opti", 1900, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_CHOSEN);
  test_eq_str(c.chosen, "opti");
  /* a short tail, often lost to errors, still has the share */
  set_counts(&c, 0, 1900, "uni-inf", 1200, "mbt", 1);
  set_counts(&c, 1, 1900, "uni-inf", 1500, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_str(c.chosen, "uni-inf");
  /* untailed at the left end, the tail of mbt at the right end: the
     default */
  set_counts(&c, 0, 1900, "uni-inf", 3, NULL, 0);
  set_counts(&c, 1, 1900, "mbt", 1800, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_CHOSEN);
  test_eq_int((int)c.ends[0].state, SCHEME_END_UNTAILED);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* untailed at both ends: the default, not the scheme without tails */
  set_counts(&c, 1, 1900, "mbt", 5, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_UNTAILED);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* ... also with too few at the other end */
  set_counts(&c, 0, 30, "opti", 1, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_UNTAILED);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* two tails at an end: ambiguous, the default */
  set_counts(&c, 0, 1900, "opti", 900, "mbt", 850);
  set_counts(&c, 1, 1900, "opti", 950, "mbt", 800);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_AMBIGUOUS);
  test_eq_int((int)c.ends[0].state, SCHEME_END_AMBIGUOUS);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* ... also when the second has much less, but not a tenth */
  set_counts(&c, 0, 1900, "opti", 1500, "mbt", 160);
  set_counts(&c, 1, 1900, "opti", 1500, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_AMBIGUOUS);
  /* too few termini at both ends: not found */
  set_counts(&c, 0, SCHEME_CHOICE_MIN_ENDS - 1, "opti", 40, NULL, 0);
  set_counts(&c, 1, 3, "opti", 3, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_NOT_FOUND);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* too few at one end: the other one decides, if it tells one scheme */
  set_counts(&c, 1, 400, "opti", 390, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_str(c.chosen, "opti");
  set_counts(&c, 1, 400, "mbt", 390, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_CHOSEN);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* tails of no built-in scheme */
  set_counts(&c, 0, 1900, "opti", 1800, NULL, 0);
  set_counts(&c, 1, 1900, "mbt", 1800, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_NO_SCHEME);
  test_eq_str(c.chosen, SCHEME_DEFAULT_A);
  /* the tail of Uni-13/Inf1 at the right end, none at the left end: the
     scheme of those primers, with the bare terminus at the right end */
  size_t inf13 = scheme_index(&c, "uni12-inf13");
  test_assert(inf13 != SIZE_MAX);
  test_eq_size(c.scheme_tail[inf13][0], SCHEME_CHOICE_NO_TAIL);
  test_eq_size(c.scheme_tail[inf13][1], c.scheme_tail[inf][1]);
  c.ends[0].termini = 1900;
  memset(c.ends[0].count, 0, sizeof(c.ends[0].count));
  set_counts(&c, 1, 1900, "uni12-inf13", 1200, NULL, 0);
  scheme_choice_judge(&c);
  test_eq_int((int)c.outcome, SCHEME_CHOICE_CHOSEN);
  test_eq_str(c.chosen, "uni12-inf13");
  /* the counting: a read of the Opti1 primers, in either orientation */
  for (size_t e = 0; e < 2; e++) {
    c.ends[e].termini = 0;
    memset(c.ends[e].count, 0, sizeof(c.ends[e].count));
  }
  primer_search_t *search = primer_search_new();
  const char *template = "TTTCCCGGGAAATTTCCCGGGAAATTTCCCGGGAAA";
  char *r = test_read("ACGTTGCAACGTTGCA", PRIMERS_OPTI_TAIL
                      PRIMERS_TERMINUS_12, template,
                      PRIMERS_OPTI_TAIL PRIMERS_TERMINUS_13);
  char rc[256];
  scheme_choice_count_read(&c, search, r, strlen(r), 100, rc);
  free(r);
  test_eq_size(c.ends[0].termini, 1);
  test_eq_size(c.ends[1].termini, 1);
  test_eq_size(c.ends[0].count[c.scheme_tail[opti][0]], 1);
  test_eq_size(c.ends[1].count[c.scheme_tail[opti][1]], 1);
  /* a tail with an error in front of the terminus counts; one not
     directly in front of it (three bases between) does not, at either
     end */
  r = test_read("ACGTTGCAACGTTGCA", "GTTACGAGCC" PRIMERS_TERMINUS_12,
                template, PRIMERS_INF_TAIL_RIGHT "TCA" PRIMERS_TERMINUS_13);
  scheme_choice_count_read(&c, search, r, strlen(r), 100, rc);
  free(r);
  test_eq_size(c.ends[0].count[c.scheme_tail[opti][0]], 2);
  test_eq_size(c.ends[1].termini, 2);
  for (size_t k = 0; k < c.ends[1].n_tails; k++)
    test_eq_size(c.ends[1].count[k], k == c.scheme_tail[opti][1] ? 1 : 0);
  r = test_read("ACGTTGCAACGTTGCA", "GGGGGGTCA" PRIMERS_TERMINUS_12,
                template, PRIMERS_TERMINUS_13);
  scheme_choice_count_read(&c, search, r, strlen(r), 100, rc);
  free(r);
  test_eq_size(c.ends[0].termini, 3);
  test_eq_size(c.ends[0].count[c.scheme_tail[inf][0]], 0);
  test_eq_size(c.ends[1].termini, 3);
  /* an untailed terminus, and the termini of influenza B, which are not
     taken for those of influenza A */
  r = test_read("ACGTTGCAACGTTGCA", PRIMERS_TERMINUS_12, template,
                PRIMERS_IBV_TAIL_RIGHT PRIMERS_TERMINUS_B_10 "CGAGC");
  scheme_choice_count_read(&c, search, r, strlen(r), 100, rc);
  free(r);
  test_eq_size(c.ends[0].termini, 4);
  test_eq_size(c.ends[0].count[c.scheme_tail[opti][0]], 2);
  test_eq_size(c.ends[1].termini, 3);
  r = test_read("ACGTTGCAACGTTGCA",
                PRIMERS_IBV_TAIL_LEFT PRIMERS_TERMINUS_B_9 "GGAGC", template,
                PRIMERS_TERMINUS_13);
  scheme_choice_count_read(&c, search, r, strlen(r), 100, rc);
  free(r);
  test_eq_size(c.ends[0].termini, 4);
  test_eq_size(c.ends[1].termini, 4);
  /* a terminus beyond the window is not counted */
  r = test_read("ACGTTGCAACGTTGCA", PRIMERS_TERMINUS_12, template,
                PRIMERS_TERMINUS_13);
  scheme_choice_count_read(&c, search, r, strlen(r), 0, rc);
  free(r);
  test_eq_size(c.ends[0].termini, 4);
  test_eq_size(c.ends[1].termini, 4);
  primer_search_delete(search);
  /* the errors of a tail ending at a position */
  test_eq((int)scheme_choice_tail_errors("GGGGGG", 6, "ACGGGGGGT",
                                         8), 0, int, "%d");
  test_eq((int)scheme_choice_tail_errors("GGGGGG", 6, "ACGGGGGGT",
                                         9), 1, int, "%d");
  test_eq((int)scheme_choice_tail_errors("GGGGGG", 6, "ACGGAGGGT",
                                         8), 1, int, "%d");
  test_eq((int)scheme_choice_tail_errors("GGGGGG", 6, "GGG",
                                         3), 3, int, "%d");
  scheme_choice_free(&c);
  delete_logger(logger);
}
