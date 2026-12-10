/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "counter-test.h"
#include "counter.h"
#include "counter-save.h"
#include "counter-add.h"
#include "logger.h"
#include "test.h"

/* --- unit tests --- */

/* an amplicon with both ends found, from <from> to <to> (the template is
   between them), the left end internal at <site> of reference 1 */
static amplicon_t test_amplicon(long from, long to, long site) {
  amplicon_t a;
  memset(&a, 0, sizeof(a));
  a.strand = STRAND_PLUS;
  a.left.found = a.right.found = true;
  a.left.variant = 1;
  a.left.hit.end = from - 1;
  a.right.hit.start = to + 1;
  a.left.origin = ORIGIN_INTERNAL;
  a.left.ref.mapped = true;
  a.left.ref.ref_index = 1;
  a.left.ref.ref_start = site;
  a.right.origin = ORIGIN_TERMINAL;
  a.keep_from = from;
  a.keep_to = to;
  return a;
}

/* the coverage of reads with both ends mapped on a reference of 2000
   bases: one spanning it all, one with an internal deletion */
static void test_deletion_coverage(const scheme_t *sc) {
  static char seq[2001];
  memset(seq, 'A', 2000);
  fasta_record_t rec = {"r", "", seq, 2000};
  fasta_t refs = {&rec, 1};
  counter_t *c = counter_new(sc, &refs);
  amplicon_t a = test_amplicon(30, 2029, 0);
  a.left.origin = ORIGIN_TERMINAL;
  a.left.ref.ref_index = a.right.ref.ref_index = 0;
  a.right.ref.mapped = true;
  a.right.ref.ref_start = 1999;    /* the last base of the template */
  counter_add_read(c, &a, 2100);   /* 2000 bases over 2000: complete */
  a.keep_to = 429;
  counter_add_read(c, &a, 500);    /* 400 bases over 2000: a deletion */
  size_t *cov;
  XMALLOC(cov, sizeof(size_t) * 2000);
  test_eq_size(counter_coverage(c, 0, COVER_TERMINAL_PLUS, cov), 1);
  test_eq_size(cov[1000], 1);
  test_eq_size(cov[1999], 1);
  test_eq_size(counter_coverage(c, 0, COVER_DELETION, cov), 1);
  test_eq_size(cov[0], 1);
  test_eq_size(cov[199], 1);
  test_eq_size(cov[200], 0);
  test_eq_size(cov[1000], 0);
  test_eq_size(cov[1799], 0);
  test_eq_size(cov[1800], 1);
  test_eq_size(cov[1999], 1);
  /* with its junction located: each flank up to the junction */
  a.junction = (junction_t){.found = true, .left_to = 100,
                            .right_from = 1700};
  counter_add_read(c, &a, 500);
  test_eq_size(counter_coverage(c, 0, COVER_DELETION, cov), 2);
  test_eq_size(cov[99], 2);
  test_eq_size(cov[100], 1);
  test_eq_size(cov[1699], 0);
  test_eq_size(cov[1700], 1);
  test_eq_size(cov[1800], 2);
  free(cov);
  counter_delete(c);
}

/* the coverage of reads of which no end mapped, placed by a probe from
   inside them, on a reference of 2000 bases */
static void test_placed_coverage(const scheme_t *sc) {
  static char seq[2001];
  memset(seq, 'A', 2000);
  fasta_record_t rec = {"r", "", seq, 2000};
  fasta_t refs = {&rec, 1};
  counter_t *c = counter_new(sc, &refs);
  /* no primer: a fragment of unknown origin */
  amplicon_t a;
  memset(&a, 0, sizeof(a));
  a.strand = STRAND_NONE;
  a.keep_to = 299;
  a.placement = (placement_t){.found = true, .ref_index = 0,
                              .ref_len = 2000, .from = 500, .to = 800};
  counter_add_read(c, &a, 300);
  /* a 5' primer whose probe did not map: internal if the amplicon starts
     inside the reference, terminal at its end (here the end from which
     an amplicon on the minus strand of the reference starts) */
  a.strand = STRAND_PLUS;
  a.left.found = true;
  counter_add_read(c, &a, 300);
  a.placement.reverse = true;
  a.placement.from = 1690;
  a.placement.to = 1990;
  counter_add_read(c, &a, 300);
  size_t *cov;
  XMALLOC(cov, sizeof(size_t) * 2000);
  test_eq_size(counter_coverage(c, 0, COVER_NO_PRIMER, cov), 1);
  test_eq_size(cov[499], 0);
  test_eq_size(cov[500], 1);
  test_eq_size(cov[799], 1);
  test_eq_size(cov[800], 0);
  test_eq_size(counter_coverage(c, 0, COVER_INTERNAL_5P_PLUS, cov), 1);
  test_eq_size(cov[500], 1);
  test_eq_size(counter_coverage(c, 0, COVER_TERMINAL_PLUS, cov), 1);
  test_eq_size(cov[1689], 0);
  test_eq_size(cov[1690], 1);
  test_eq_size(cov[1989], 1);
  free(cov);
  counter_delete(c);
}

/* the coverage of reads with one end mapped, on a reference of 2000
   bases: the span runs from the mapped end in the direction of the
   amplicon on the reference */
static void test_one_end_coverage(const scheme_t *sc) {
  static char seq[2001];
  memset(seq, 'A', 2000);
  fasta_record_t rec = {"r", "", seq, 2000};
  fasta_t refs = {&rec, 1};
  counter_t *c = counter_new(sc, &refs);
  size_t *cov;
  XMALLOC(cov, sizeof(size_t) * 2000);
  /* the left end, internal at 1000: forward, then on the minus strand */
  amplicon_t a = test_amplicon(30, 329, 1000);
  a.left.ref.ref_index = 0;
  a.left.ref.ref_len = 2000;
  counter_add_read(c, &a, 400);
  test_eq_size(counter_coverage(c, 0, COVER_INTERNAL_5P_PLUS, cov), 1);
  test_eq_size(cov[999], 0);
  test_eq_size(cov[1000], 1);
  test_eq_size(cov[1299], 1);
  test_eq_size(cov[1300], 0);
  counter_clear(c);
  a.left.ref.reverse = true;
  counter_add_read(c, &a, 400);
  test_eq_size(counter_coverage(c, 0, COVER_INTERNAL_5P_PLUS, cov), 1);
  test_eq_size(cov[700], 0);
  test_eq_size(cov[701], 1);
  test_eq_size(cov[1000], 1);
  test_eq_size(cov[1001], 0);
  counter_clear(c);
  /* the right end only, its probe forward at 100: an amplicon on the
     minus strand, which ends at 100 and started 300 bases further, far
     from the end of the reference (internal) */
  a.left.ref.mapped = false;
  a.right.ref.mapped = true;
  a.right.ref.ref_index = 0;
  a.right.ref.ref_len = 2000;
  a.right.ref.ref_start = 100;
  counter_add_read(c, &a, 400);
  test_eq_size(counter_coverage(c, 0, COVER_INTERNAL_5P_PLUS, cov), 1);
  test_eq_size(cov[99], 0);
  test_eq_size(cov[100], 1);
  test_eq_size(cov[399], 1);
  test_eq_size(cov[400], 0);
  free(cov);
  counter_delete(c);
}

void counter_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_t *sc = scheme_new_builtin("mbt", logger);
  fasta_record_t recs[2] = {{"r0", "", "ACGTACGTAC", 10},
                            {"r1", "", "ACGTACGTACGTACGTACGT", 20}};
  fasta_t refs = {recs, 2};
  counter_t *c = counter_new(sc, &refs), *sum = counter_new(sc, &refs);
  test_eq_size(counter_n_variants(c, COUNTER_LEFT), sc->n_left);
  test_eq_size(counter_n_variants(c, COUNTER_RIGHT), sc->n_right);
  test_eq_size(counter_n_length_groups(&refs), 3);
  test_eq_size(counter_n_length_groups(NULL), 1);
  test_assert(counter_sites(c, 1, COUNTER_LEFT, 1) == NULL);
  amplicon_t a = test_amplicon(30, 129, 7);
  counter_add_read(c, &a, 200);
  counter_add_written(c, 100, READ_CATEGORY_INTERNAL_5P, NULL);
  a = test_amplicon(30, 29, 7);
  counter_add_read(c, &a, 60);
  counter_add_too_short(c);
  counter_add_filtered(c, READ_CATEGORY_DELETION);
  const counter_reads_t *r = counter_reads(c);
  test_eq_size(r->reads_in, 2);
  test_eq_size(r->bases_in, 260);
  test_eq_size(r->reads_out, 1);
  test_eq_size(r->written[READ_CATEGORY_INTERNAL_5P], 1);
  test_eq_size(r->written[READ_CATEGORY_TERMINAL_5P], 0);
  test_eq_size(r->n_ends[2], 2);
  test_eq_size(r->dimers, 1);
  test_eq_size(r->too_short, 1);
  test_eq_size(r->filtered[READ_CATEGORY_DELETION], 1);
  test_eq_size(counter_reads_filtered(r), 1);
  test_eq_size(r->origin[COUNTER_LEFT][ORIGIN_INTERNAL], 2);
  test_eq_size(r->origin[COUNTER_RIGHT][ORIGIN_TERMINAL], 2);
  /* both reads were placed on a reference by their ends */
  test_eq_size(r->placed, 2);
  test_eq_size(counter_primer(c, COUNTER_LEFT, 1), 2);
  test_eq_size(counter_primer(c, COUNTER_LEFT, 0), 0);
  test_eq_size(counter_primer(c, COUNTER_RIGHT, 0), 2);
  const size_t *s = counter_sites(c, 1, COUNTER_LEFT, 1);
  test_assert(s != NULL);
  test_eq_size(s[7], 2);
  test_eq_size(s[6], 0);
  /* only the primer found (left primer 1) has the site */
  test_eq_size(counter_sites(c, 1, COUNTER_LEFT, 0)[7], 0);
  test_eq_size(counter_sites(c, 1, COUNTER_RIGHT, 0)[7], 0);
  test_eq_size(counter_n_site_primers(c, COUNTER_LEFT), sc->n_left);
  test_eq_size(counter_n_site_primers(c, COUNTER_RIGHT),
               sc->n_right + sc->n_left);
  test_assert(counter_sites(c, 0, COUNTER_LEFT, 1) == NULL);
  /* coverage: the read is internal on the plus strand of reference 1,
     its span [7, 7 + 100) clamped to the reference length (20) */
  size_t cov[32];
  test_eq_size(counter_coverage(c, 1, COVER_INTERNAL_5P_PLUS, cov), 1);
  test_eq_size(cov[7], 1);
  test_eq_size(cov[19], 1);
  test_eq_size(cov[6], 0);
  test_eq_size(counter_coverage(c, 1, COVER_TERMINAL_PLUS, cov), 0);
  test_eq_size(counter_coverage(c, 0, COVER_INTERNAL_5P_PLUS, cov), 0);
  /* the length of the template (100), in the group of reference 1; the
     dimer has none */
  test_eq_size(lengths_count(counter_lengths(c), 1, 10), 1);
  /* the sum of two counters */
  counter_merge(sum, c);
  counter_merge(sum, c);
  test_eq_size(counter_reads(sum)->reads_in, 4);
  test_eq_size(counter_reads(sum)->placed, 4);
  test_eq_size(counter_primer(sum, COUNTER_LEFT, 1), 4);
  test_eq_size(counter_sites(sum, 1, COUNTER_LEFT, 1)[7], 4);
  test_eq_size(lengths_count(counter_lengths(sum), 1, 10), 2);
  /* saved and loaded (added): the same counts, twice */
  FILE *f = tmpfile();
  test_assert(f != NULL);
  counter_save(sum, f);
  rewind(f);
  counter_t *loaded = counter_new(sc, &refs);
  test_assert(counter_load(loaded, f));
  rewind(f);
  test_assert(counter_load(loaded, f));
  test_eq_size(counter_reads(loaded)->reads_in, 8);
  test_eq_size(counter_reads(loaded)->written[READ_CATEGORY_INTERNAL_5P], 4);
  test_eq_size(counter_reads(loaded)->filtered[READ_CATEGORY_DELETION], 4);
  test_eq_size(counter_reads(loaded)->placed, 8);
  test_eq_size(counter_reads(loaded)->origin[COUNTER_LEFT][ORIGIN_INTERNAL],
               8);
  test_eq_size(counter_primer(loaded, COUNTER_LEFT, 1), 8);
  test_eq_size(counter_sites(loaded, 1, COUNTER_LEFT, 1)[7], 8);
  test_eq_size(lengths_count(counter_lengths(loaded), 1, 10), 4);
  test_eq_size(counter_coverage(loaded, 1, COVER_INTERNAL_5P_PLUS, cov), 4);
  test_eq_size(cov[7], 4);
  /* not a file of counts, or incomplete */
  rewind(f);
  fputs("something else\n", f);
  rewind(f);
  test_assert(!counter_load(loaded, f));
  fclose(f);
  f = tmpfile();
  fputs("flucut-counts 1\nreads 1 2\n", f);
  rewind(f);
  test_assert(!counter_load(loaded, f));
  fclose(f);
  counter_delete(loaded);
  test_deletion_coverage(sc);
  test_placed_coverage(sc);
  test_one_end_coverage(sc);
  counter_clear(sum);
  test_eq_size(counter_reads(sum)->reads_in, 0);
  test_eq_size(counter_sites(sum, 1, COUNTER_LEFT, 1)[7], 0);
  test_eq_size(counter_primer(sum, COUNTER_LEFT, 1), 0);
  counter_delete(c);
  counter_delete(sum);
  scheme_delete(sc);
  delete_logger(logger);
}
