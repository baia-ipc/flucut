/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "chimera.h"
#include "chimera-test.h"
#include "fasta.h"
#include "logger.h"
#include "primers.h"
#include "reference.h"
#include "reference-index.h"
#include "scheme.h"
#include "test.h"

/* split <read> and check the parts (<n> pairs of from and to) */
static void check_parts(chimera_finder_t *f, const char *read, size_t n,
    const long *expected) {
  chimera_part_t parts[CHIMERA_MAX_PARTS];
  test_eq_size(chimera_finder_run(f, read, strlen(read), parts), n);
  for (size_t i = 0; i < n; i++) {
    test_eq_long(parts[i].from, expected[2 * i]);
    test_eq_long(parts[i].to, expected[2 * i + 1]);
  }
}

/* a read which runs through a site of its segment up to the end of the
   reference, and goes on with a primer and its tail, which no reference
   holds: not cut, as only the bases the reference has are compared; a
   match near the end of a segment, with less than a probe of the
   segment after it, followed by another amplicon, is still cut */
static void test_end_of_reference(const scheme_t *sc) {
  enum { BODY = 200, TAIL = 40, SEG = BODY + 12 + TAIL };
  const char *uni12 = "AGCAAAAGCAGG";
  const char *rc_site = "CCTGCTATAGCT";  /* similar to the rc of Uni12 */
  const char *end13 = "CCTTGTTTCTACT";   /* rc of Uni13 */
  unsigned long state = 23;
  char a[BODY + 1], b[BODY + 1], c[TAIL + 1], d[11], other[BODY + 1];
  test_random_dna_seq(a, BODY, &state);
  test_random_dna_seq(b, BODY, &state);
  test_random_dna_seq(c, TAIL, &state);
  test_random_dna_seq(d, 10, &state);
  test_random_dna_seq(other, BODY, &state);
  /* a segment with the site TAIL bases before its end, and one with
     the terminus 10 bases before its end */
  char seg1[SEG + 1], seg2[BODY + 13 + 10 + 1];
  snprintf(seg1, sizeof(seg1), "%s%s%s", a, rc_site, c);
  snprintf(seg2, sizeof(seg2), "%s%s%s", b, end13, d);
  fasta_record_t recs[2] = {{"s1", "", seg1, SEG},
                            {"s2", "", seg2, BODY + 13 + 10}};
  fasta_t fa = {recs, 2};
  reference_index_t *ix = reference_index_new(&fa);
  reference_set_t *rs = reference_set_new(ix, 32, 0.2);
  chimera_finder_t *f = chimera_finder_new(sc, 0.2, 100);
  chimera_finder_use_references(f, rs);
  char read[1024], rc_read[1024];
  long whole[2] = {0, 0};

  /* the bases after the site differ from the reference at one in four,
     so that no probe of them is located, and they still fit it */
  snprintf(read, sizeof(read), "%s%s%s%s%s", uni12, seg1, end13,
           "ACGCGTGATC", other);
  for (long i = 12 + BODY + 12; i < 12 + SEG; i += 4)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);
  /* the same read on the other strand */
  size_t len = strlen(read);
  primers_reverse_complement(read, len, rc_read);
  rc_read[len] = '\0';
  check_parts(f, rc_read, 1, whole);
  /* the same with a window shorter than the TAIL bases between the site
     and the primer of the end: the primer is then not taken as the
     better match of the 3' end (chimera.h), and only the comparison
     with the bases the reference has keeps the read whole */
  chimera_finder_t *narrow = chimera_finder_new(sc, 0.2, TAIL / 2);
  chimera_finder_use_references(narrow, rs);
  check_parts(narrow, read, 1, whole);
  check_parts(narrow, rc_read, 1, whole);
  chimera_finder_delete(narrow);

  /* the terminus, then another amplicon */
  snprintf(read, sizeof(read), "%s%s%s%s", uni12, b, end13, other);
  long two[4] = {0, 12 + BODY + 13 - 1, 12 + BODY + 13,
                 (long)strlen(read) - 1};
  check_parts(f, read, 2, two);

  chimera_finder_delete(f);
  reference_set_delete(rs);
  reference_index_delete(ix);
}

/* a site similar to a primer 30 bases before the 3' end of a segment,
   in reads which go on with another amplicon: not cut at the site when
   the primer of the 3' end follows with fewer errors, on either strand;
   cut there when that primer has as many errors, and at a site near
   the 5' end, which a better primer of that end does not prevent */
static void test_better_primer_outside(const scheme_t *sc) {
  enum { BODY = 200, NEAR = 30, SEG = BODY + 12 + NEAR };
  const char *uni12 = "AGCAAAAGCAGG";
  const char *site = "AGCTATAGCAGG";     /* Uni12 with two errors */
  const char *rc_site = "CCTGCTATAGCT";
  const char *end13 = "CCTTGTTTCTACT";   /* rc of Uni13 */
  const char *end13_2 = "CCTTGTATCTAGT"; /* the same with two errors */
  unsigned long state = 37;
  char a[BODY + 1], c[NEAR + 1], other[BODY + 1];
  test_random_dna_seq(a, BODY, &state);
  test_random_dna_seq(c, NEAR, &state);
  test_random_dna_seq(other, BODY, &state);
  /* a segment with the site near its 3' end, one with it near its 5'
     end */
  char seg3[SEG + 1], seg5[SEG + 1];
  snprintf(seg3, sizeof(seg3), "%s%s%s", a, rc_site, c);
  snprintf(seg5, sizeof(seg5), "%s%s%s", c, site, a);
  fasta_record_t recs[2] = {{"s3", "", seg3, SEG}, {"s5", "", seg5, SEG}};
  fasta_t fa = {recs, 2};
  reference_index_t *ix = reference_index_new(&fa);
  reference_set_t *rs = reference_set_new(ix, 32, 0.2);
  chimera_finder_t *f = chimera_finder_new(sc, 0.2, 100);
  chimera_finder_use_references(f, rs);
  char read[1024], rc_read[1024];

  /* the primer of the 3' end without errors: cut after it only */
  snprintf(read, sizeof(read), "%s%s%s%s", uni12, seg3, end13, other);
  size_t len = strlen(read);
  long after_end[4] = {0, 12 + SEG + 13 - 1, 12 + SEG + 13, (long)len - 1};
  check_parts(f, read, 2, after_end);
  primers_reverse_complement(read, len, rc_read);
  rc_read[len] = '\0';
  long before_start[4] = {0, BODY - 1, BODY, (long)len - 1};
  check_parts(f, rc_read, 2, before_start);

  /* the same primer with as many errors as the site: cut at the site */
  snprintf(read, sizeof(read), "%s%s%s%s", uni12, seg3, end13_2, other);
  len = strlen(read);
  chimera_part_t parts[CHIMERA_MAX_PARTS];
  test_assert(chimera_finder_run(f, read, len, parts) >= 2);
  test_eq_long(parts[0].to, 12 + BODY + 12 - 1);

  /* a site near the 5' end, Uni12 before it: cut at both */
  snprintf(read, sizeof(read), "%s%s%s%s", other, uni12, seg5, end13);
  len = strlen(read);
  long three[6] = {0, BODY - 1, BODY, BODY + 12 + NEAR - 1,
                   BODY + 12 + NEAR, (long)len - 1};
  check_parts(f, read, 3, three);

  chimera_finder_delete(f);
  reference_set_delete(rs);
  reference_index_delete(ix);
}

/* a read which runs through a site of its segment, kept for its sample
   as two references which each match one half of the read better (the
   probe after the site lies on the one, those before it on the other):
   the two halves are placed on the same segment, and the read is not
   cut */
static void test_two_references(const scheme_t *sc) {
  enum { HALF = 200, LEN = 12 + 2 * HALF + 12 + 13 };
  const char *start = "AGCAAAAGCAGG", *end = "CCTTGTTTCTACT";
  const char *site = "AGCTATAGCAGG";
  unsigned long state = 23;
  char a[HALF + 1], b[HALF + 1], a2[HALF + 1], b2[HALF + 1];
  test_random_dna_seq(a, HALF, &state);
  test_random_dna_seq(b, HALF, &state);
  test_random_dna_seq(a2, HALF, &state);
  test_random_dna_seq(b2, HALF, &state);
  char one[LEN + 1], two[LEN + 1];
  snprintf(one, sizeof(one), "%s%s%s%s%s", start, a, site, b2, end);
  snprintf(two, sizeof(two), "%s%s%s%s%s", start, a2, site, b, end);
  char *desc = (char *)"Influenza A virus (A/test/2020(H5N1)) segment 1 "
                       "polymerase PB2 (PB2) gene, complete cds";
  fasta_record_t recs[2] = {{"one", desc, one, LEN}, {"two", desc, two, LEN}};
  fasta_t fa = {recs, 2};
  reference_index_t *ix = reference_index_new(&fa);
  reference_set_t *rs = reference_set_new(ix, 32, 0.2);
  chimera_finder_t *f = chimera_finder_new(sc, 0.2, 100);
  chimera_finder_use_references(f, rs);
  char read[1024];
  snprintf(read, sizeof(read), "%s%s%s%s%s", start, a, site, b, end);
  long whole[2] = {0, (long)strlen(read) - 1};
  check_parts(f, read, 1, whole);
  chimera_finder_delete(f);
  reference_set_delete(rs);
  reference_index_delete(ix);
}

void chimera_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_t *sc = scheme_new_builtin(SCHEME_DEFAULT, logger);
  enum { BODY = 200, SEG = 2 * BODY + 12 };
  const char *uni12 = "AGCAAAAGCAGG";
  const char *site = "AGCTATAGCAGG";      /* a site similar to Uni12 */
  const char *end13 = "CCTTGTTTCTACT";    /* rc of Uni13 */
  const char *start13 = "AGTAGAAACAAGG";  /* Uni13 */
  const char *gap = "ACGTTGCAACGTTGCAACGT";
  unsigned long state = 11;
  char a[BODY + 1], b[BODY + 1], other[BODY + 1], rc_a[BODY + 1];
  test_random_dna_seq(a, BODY, &state);
  test_random_dna_seq(b, BODY, &state);
  test_random_dna_seq(other, BODY, &state);
  primers_reverse_complement(a, BODY, rc_a);
  rc_a[BODY] = '\0';
  /* the segment: two halves around the site */
  char segment[SEG + 1];
  snprintf(segment, sizeof(segment), "%s%s%s", a, site, b);
  fasta_record_t rec = {"s", "", segment, SEG};
  fasta_t fa = {&rec, 1};
  reference_index_t *ix = reference_index_new(&fa);
  reference_set_t *rs = reference_set_new(ix, 32, 0.2);
  chimera_finder_t *f = chimera_finder_new(sc, 0.2, 100);
  char read[1024];
  long whole[2] = {0, 0};

  /* one amplicon: not split */
  snprintf(read, sizeof(read), "%s%s%s", uni12, a, end13);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);

  /* two amplicons: cut after the end of the first and before the start
     of the second, on either strand */
  snprintf(read, sizeof(read), "%s%s%s%s%s%s", uni12, a, end13, gap,
           uni12, b);
  long two[4] = {0, 12 + BODY + 13 - 1, 12 + BODY + 13 + 20,
                 (long)strlen(read) - 1};
  check_parts(f, read, 2, two);
  snprintf(read, sizeof(read), "%s%s%s%s%s%s", uni12, a, end13, gap,
           start13, b);
  two[3] = (long)strlen(read) - 1;
  check_parts(f, read, 2, two);

  /* a primer inside a read, without the end of an amplicon before it:
     a junction only with references */
  snprintf(read, sizeof(read), "%s%s%s%s", uni12, other, uni12, b);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);
  chimera_finder_use_references(f, rs);
  long single[4] = {0, 12 + BODY - 1, 12 + BODY, (long)strlen(read) - 1};
  check_parts(f, read, 2, single);

  /* the end of an amplicon on the other strand, then other bases */
  snprintf(read, sizeof(read), "%s%s%s", rc_a, "CCTGCTTTTGCT", other);
  long after[4] = {0, BODY + 12 - 1, BODY + 12, (long)strlen(read) - 1};
  check_parts(f, read, 2, after);

  /* the read runs through the site of the segment: not split */
  snprintf(read, sizeof(read), "%s%s", uni12, segment);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);

  /* the same, the bases before the site differing from the reference:
     those further away still tell that the read runs through it */
  memcpy(read + 12 + BODY - 24, "ACGTACGTACGTACGTACGTACGT", 24);
  check_parts(f, read, 1, whole);

  /* a read of a complete amplicon which runs through the site, of a
     sample far from the reference: a probe of the bases before the site
     is not located (one base in four differs), while the bases still
     fit the reference there, and the read is not split */
  snprintf(read, sizeof(read), "%s%s", uni12, segment);
  whole[1] = (long)strlen(read) - 1;
  for (long i = 12; i < 12 + BODY; i += 4)
    read[i] = read[i] == 'A' ? 'C' : 'A';
  check_parts(f, read, 1, whole);

  /* a read with an internal deletion whose junction holds the site:
     the bases before it lie farther from those after it on the
     reference, in the same order, so the read is one template */
  snprintf(read, sizeof(read), "%s%.100s%s%s", uni12, a, site, b + 100);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);

  /* a pair at the start of a read: the bases before it are no amplicon
     (the primer of the read end is one of the two matches) */
  snprintf(read, sizeof(read), "%.8s%s%s%s", other, end13, uni12, b);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);

  /* the start of an amplicon with a tailed primer (the reverse
     complement of the right end): cut before the tail, which goes with
     its primer */
  char rc_b[BODY + 1];
  primers_reverse_complement(b, BODY, rc_b);
  rc_b[BODY] = '\0';
  snprintf(read, sizeof(read), "%s%s%s%s", uni12, other,
           "ACGCGTGATCAGTAGAAACAAGG", rc_b);
  long tailed[4] = {0, 12 + BODY - 1, 12 + BODY, (long)strlen(read) - 1};
  check_parts(f, read, 2, tailed);

  /* a match just after the primer of the start of the read: the few
     bases before it do not tell where the read comes from */
  snprintf(read, sizeof(read), "%s%.8s%s%s", uni12, a, "CCTGCTTTTGCT",
           other);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f, read, 1, whole);

  /* a pair with errors: two matches next to each other by chance are
     common with more than CHIMERA_MAX_PAIR_ERRORS errors together */
  chimera_finder_t *loose = chimera_finder_new(sc, 0.3, 100);
  snprintf(read, sizeof(read), "%s%s%s%s%s%s", uni12, other,
           "CCTTCTTTCTACT", gap, "AGCAAATGCAGG", other);
  long noisy[4] = {0, 12 + BODY + 13 - 1, 12 + BODY + 13 + 20,
                   (long)strlen(read) - 1};
  check_parts(loose, read, 2, noisy);
  snprintf(read, sizeof(read), "%s%s%s%s%s%s", uni12, other,
           "CCTTCTTACTACT", gap, "AGCTAATGCAGG", other);
  whole[1] = (long)strlen(read) - 1;
  check_parts(loose, read, 1, whole);
  chimera_finder_delete(loose);

  /* a pair in a read which runs through it (a segment which holds the
     two matches): not split with references, which tell */
  enum { SEG2 = 2 * BODY + 13 + 20 + 12 };
  char segment2[SEG2 + 1];
  snprintf(segment2, sizeof(segment2), "%s%s%s%s%s", a, end13, gap, uni12,
           b);
  fasta_record_t rec2 = {"t", "", segment2, SEG2};
  fasta_t fa2 = {&rec2, 1};
  reference_index_t *ix2 = reference_index_new(&fa2);
  reference_set_t *rs2 = reference_set_new(ix2, 32, 0.2);
  chimera_finder_t *f2 = chimera_finder_new(sc, 0.2, 100);
  snprintf(read, sizeof(read), "%s%s", uni12, segment2);
  long through[4] = {0, 12 + BODY + 13 - 1, 12 + BODY + 13 + 20,
                     (long)strlen(read) - 1};
  check_parts(f2, read, 2, through);
  chimera_finder_use_references(f2, rs2);
  whole[1] = (long)strlen(read) - 1;
  check_parts(f2, read, 1, whole);
  chimera_finder_delete(f2);
  reference_set_delete(rs2);
  reference_index_delete(ix2);

  test_end_of_reference(sc);
  test_better_primer_outside(sc);
  test_two_references(sc);

  /* an empty read */
  chimera_part_t parts[CHIMERA_MAX_PARTS];
  test_eq_size(chimera_finder_run(f, "", 0, parts), 0);

  chimera_finder_delete(f);
  reference_set_delete(rs);
  reference_index_delete(ix);
  scheme_delete(sc);
  delete_logger(logger);
}
