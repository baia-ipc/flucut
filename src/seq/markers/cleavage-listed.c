/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdbool.h>
#include <string.h>
#include "cleavage-listed.h"
#include "cleavage-site.h"
#include "test.h"

#define CLEAVAGE_LISTED_DEFINE
#include "cleavage-motifs-table.h"

size_t cleavage_listed_n(void) {
  return CLEAVAGE_N_LISTED;
}

const cleavage_listed_t* cleavage_listed_row(size_t i) {
  assert(i < CLEAVAGE_N_LISTED);
  return CLEAVAGE_LISTED + i;
}

static bool ends_with(const char *aa, size_t len, const char *motif) {
  size_t m = strlen(motif);
  return m <= len && memcmp(aa + len - m, motif, m) == 0;
}

/* the length of the longest listed motif the residues end with, 0 if none */
static size_t longest_match(const char *aa, size_t len) {
  size_t best = 0;
  for (size_t i = 0; i < CLEAVAGE_N_LISTED; i++) {
    size_t m = strlen(CLEAVAGE_LISTED[i].aa);
    if (m > best && ends_with(aa, len, CLEAVAGE_LISTED[i].aa))
      best = m;
  }
  return best;
}

void cleavage_listed_find(const char *aa, cleavage_listed_match_t *out) {
  assert(aa != NULL);
  assert(out != NULL);
  memset(out, 0, sizeof(cleavage_listed_match_t));
  out->listing = CLEAVAGE_NOT_LISTED;
  size_t len = strlen(aa);
  size_t best = longest_match(aa, len);
  if (best == 0)
    return;
  bool low = false, high = false, h5 = false, h7 = false;
  for (size_t i = 0; i < CLEAVAGE_N_LISTED; i++) {
    const cleavage_listed_t *row = CLEAVAGE_LISTED + i;
    if (strlen(row->aa) != best || !ends_with(aa, len, row->aa))
      continue;
    if (out->rows == 0)
      out->aa = row->aa;
    out->rows++;
    low |= row->phenotype != CLEAVAGE_LISTED_HIGH;
    high |= row->phenotype != CLEAVAGE_LISTED_LOW;
    h5 |= strcmp(row->subtype, "H5") == 0;
    h7 |= strcmp(row->subtype, "H7") == 0;
  }
  out->listing = low && high ? CLEAVAGE_LISTED_AS_BOTH :
                 high ? CLEAVAGE_LISTED_AS_HIGH : CLEAVAGE_LISTED_AS_LOW;
  out->subtype = h5 && h7 ? "H5/H7" : h5 ? "H5" : "H7";
}

size_t cleavage_listed_entries(const char *aa, const cleavage_listed_t **out,
    size_t max) {
  assert(aa != NULL);
  size_t n = 0;
  for (size_t i = 0; i < CLEAVAGE_N_LISTED; i++) {
    if (strcmp(CLEAVAGE_LISTED[i].aa, aa) != 0)
      continue;
    if (n < max)
      out[n] = CLEAVAGE_LISTED + i;
    n++;
  }
  return n;
}

const char* cleavage_listed_phenotype_name(size_t phenotype) {
  switch (phenotype) {
    case CLEAVAGE_LISTED_LOW: return "LP";
    case CLEAVAGE_LISTED_HIGH: return "HP";
    default: return "LP/HP";
  }
}

const char* cleavage_listing_name(size_t listing) {
  static const char *names[CLEAVAGE_N_LISTINGS] = {
    "not_listed", "listed_low", "listed_high", "listed_both" };
  assert(listing < CLEAVAGE_N_LISTINGS);
  return names[listing];
}

/* --- unit tests --- */

static void test_find(void) {
  cleavage_listed_match_t m;
  /* the low pathogenic H5 site, with the residues of HA1 before it */
  cleavage_listed_find("GSSPQRETR", &m);
  test_eq_size(m.listing, CLEAVAGE_LISTED_AS_LOW);
  test_eq_str(m.aa, "PQRETR");
  test_eq_str(m.subtype, "H5");
  /* the Gs/Gd site, and a longer listed motif which ends like it:
     the longer decides */
  cleavage_listed_find("NTYSPQRERRRKKR", &m);
  test_eq_size(m.listing, CLEAVAGE_LISTED_AS_HIGH);
  test_eq_str(m.aa, "PQRERRRKKR");
  /* listed as LP in one virus and HP in two others */
  cleavage_listed_find("SPQRKKR", &m);
  test_eq_size(m.listing, CLEAVAGE_LISTED_AS_BOTH);
  test_eq_str(m.aa, "PQRKKR");
  /* a motif of H7 */
  cleavage_listed_find("PENPKQAYRKRMTR", &m);
  test_eq_size(m.listing, CLEAVAGE_LISTED_AS_HIGH);
  test_eq_str(m.subtype, "H7");
  /* an insertion that is not listed, and residues too short to match */
  cleavage_listed_find("SPQRERRRKRKR", &m);
  test_eq_size(m.listing, CLEAVAGE_NOT_LISTED);
  test_assert(m.aa == NULL);
  cleavage_listed_find("RKKR", &m);
  test_eq_size(m.listing, CLEAVAGE_NOT_LISTED);
}

static void test_entries(void) {
  const cleavage_listed_t *rows[8];
  /* listed for three clades */
  size_t n = cleavage_listed_entries("PQRERRRKR", rows, 8);
  test_eq_size(n, 3);
  test_eq_str(rows[0]->subtype, "H5");
  test_eq_size(rows[2]->phenotype, CLEAVAGE_LISTED_HIGH);
  /* more rows than the room: the count is still the number of rows */
  test_eq_size(cleavage_listed_entries("PQRERRRKR", rows, 1), 3);
  test_eq_size(cleavage_listed_entries("PQRERRRKRX", rows, 8), 0);
  test_eq_str(cleavage_listed_phenotype_name(CLEAVAGE_LISTED_VARIABLE),
              "LP/HP");
}

static void test_basic_run(void) {
  test_eq_size(cleavage_basic_run("SPQRETR"), 1);
  test_eq_size(cleavage_basic_run("SPQRERRRKR"), 5);
  test_eq_size(cleavage_basic_run("SPQRKKR"), 4);
  test_eq_size(cleavage_basic_run("PQRKKRS"), 0);
  test_eq_size(cleavage_basic_run(""), 0);
}

static void test_table(void) {
  test_assert(cleavage_listed_n() > 100);
  for (size_t i = 0; i < cleavage_listed_n(); i++) {
    const cleavage_listed_t *row = cleavage_listed_row(i);
    test_assert(strlen(row->aa) >= 6);
    test_assert(row->aa[0] == 'P' || row->aa[0] == 'H');
    test_assert(strcmp(row->subtype, "H5") == 0 ||
                strcmp(row->subtype, "H7") == 0);
  }
}

void cleavage_listed_test(void) {
  test_find();
  test_entries();
  test_basic_run();
  test_table();
}
