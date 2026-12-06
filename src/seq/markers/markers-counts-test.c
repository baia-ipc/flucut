/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "marker-counts.h"
#include "markers-counts-test.h"
#include "test.h"

/* --- merged, saved and loaded --- */

static void test_save_load(void) {
  marker_counts_t a, b;
  marker_counts_clear(&a);
  marker_counts_clear(&b);
  marker_counts_set_reference(&a, MARKER_PB2_627, "E", "QSRMQFSS");
  for (size_t i = 0; i < 30; i++) {
    marker_counts_searched(&a, MARKER_PB2_627);
    marker_counts_add(&a, MARKER_PB2_627, i < 25 ? "E" : "K");
    marker_counts_add_anchor(&a, MARKER_PB2_627, "QSRMQFSS");
  }
  for (size_t i = 0; i < 10; i++) {
    marker_counts_searched(&b, MARKER_PB2_627);
    marker_counts_add(&b, MARKER_PB2_627, "E");
    marker_counts_add_anchor(&b, MARKER_PB2_627, "QSRMQFSS");
  }
  marker_counts_merge(&a, &b);
  marker_result_t r;
  marker_result_of(&a, MARKER_PB2_627, &r);
  test_eq_size(r.reads, 40);
  test_eq_size(r.value_reads, 35);

  /* saved and read back: the same counts */
  char *buf = NULL;
  size_t size = 0;
  FILE *file = open_memstream(&buf, &size);
  marker_counts_save(&a, file);
  fclose(file);
  marker_counts_t loaded;
  marker_counts_clear(&loaded);
  for (char *line = strtok(buf, "\n"); line != NULL;
       line = strtok(NULL, "\n"))
    test_assert(marker_counts_load_line(&loaded, line));
  marker_result_t r2;
  marker_result_of(&loaded, MARKER_PB2_627, &r2);
  test_eq_size(r2.searched, r.searched);
  test_eq_size(r2.reads, r.reads);
  test_eq_size(r2.value_reads, r.value_reads);
  test_eq_str(r2.value, r.value);
  test_eq_str(r2.reference_value, "E");
  test_assert(r2.anchor_support > 0.99);
  /* a line of another kind is not one of these */
  char other[] = "cleavage-reads 10 0";
  test_assert(!marker_counts_load_line(&loaded, other));
  free(buf);
}

/* the reads whose value finds no slot are counted as reads, which can
   only lower the share reported */
static void test_overflow(void) {
  marker_counts_t c;
  marker_counts_clear(&c);
  char value[MARKER_VALUE_MAX + 1];
  for (size_t i = 0; i < MARKER_VALUES + 50; i++) {
    marker_counts_searched(&c, MARKER_PB1_F2);
    snprintf(value, sizeof(value), "%zu", i);
    marker_counts_add(&c, MARKER_PB1_F2, value);
  }
  for (size_t i = 0; i < 100; i++)
    marker_counts_add(&c, MARKER_PB1_F2, "90");
  marker_result_t r;
  marker_result_of(&c, MARKER_PB1_F2, &r);
  test_eq_size(r.distinct, MARKER_VALUES);
  test_eq_size(r.reads, MARKER_VALUES + 150);
  test_eq_str(r.value, "90");
}

void markers_counts_test(void) {
  test_save_load();
  test_overflow();
}
