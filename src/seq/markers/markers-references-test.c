/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "anchor-site.h"
#include "cleavage-site.h"
#include "marker-read.h"
#include "markers-references-test.h"
#include "markers-test-data.h"
#include "markers.h"
#include "reference-index.h"
#include "test.h"

/* --- a segment kept as several references --- */

/* the reads of a sample are placed on any of the references kept for a
   segment: a read on another one than the reference reported is read
   with the anchors of its own reference, at its own positions (here 150
   bases farther, beyond the slack of the placement), and gives the
   residue of the sample against the reference reported; a read on a
   reference of the segment without the anchor is read as one not
   located */
static void test_sibling_references(void) {
  static char shifted[512], broken[512];
  char prefix[151];
  for (size_t i = 0; i < 150; i++)
    prefix[i] = "ACGT"[(i * 7 + i / 5) % 4];
  prefix[150] = '\0';
  snprintf(shifted, sizeof(shifted), "%s%s", prefix, PB2_627K);
  /* (no QSRMQFSS: the anchor is not in it) */
  snprintf(broken, sizeof(broken), "%s%s%s", PB2_HEAD "GAA",
           "GCTGCTGCTGCTGCTGCTGCTGCT", PB2_TAIL);
  const char *seqs[3] = {PB2_627E, shifted, broken};
  fasta_record_t recs[3];
  for (size_t i = 0; i < 3; i++)
    recs[i] = (fasta_record_t){(char *)"ref", (char *)DESC_PB2,
                               (char *)seqs[i], strlen(seqs[i])};
  fasta_t fa = {recs, 3};
  reference_index_t *ix = reference_index_new(&fa);
  marker_anchors_t *anchors = marker_anchors_new(&fa, ix, 0.2, NULL);
  const bool chosen_refs[3] = {true, false, false};
  const marker_reference_t *chosen[MARKER_N_MARKERS];
  marker_anchors_chosen(anchors, NULL, chosen_refs, NULL, chosen);
  test_assert(chosen[MARKER_PB2_627] == marker_anchors_of(anchors, 0,
                                                          MARKER_PB2_627));
  test_assert(marker_anchors_of(anchors, 1, MARKER_PB2_627) != NULL);
  test_assert(marker_anchors_of(anchors, 2, MARKER_PB2_627) == NULL);
  /* the reference chosen for the segment comes before the first one
     allowed */
  const bool second_refs[3] = {false, true, false};
  const marker_reference_t *second[MARKER_N_MARKERS];
  marker_anchors_chosen(anchors, NULL, second_refs, NULL, second);
  test_assert(second[MARKER_PB2_627] == marker_anchors_of(anchors, 1,
                                                          MARKER_PB2_627));
  /* a read carrying E, placed on the second reference */
  size_t len = strlen(PB2_627E);
  marker_span_t on_shifted = {150, 150 + (long)len - 1};
  marker_breaks_t breaks = {.covered = &on_shifted, .n_covered = 1,
                            .read_from = 0};
  marker_counts_t c;
  marker_counts_clear(&c);
  for (size_t i = 0; i < 20; i++)
    marker_read_sites(anchors, chosen, 1, &breaks, PB2_627E, len, 0.2, &c);
  marker_result_t r;
  marker_result_of(&c, MARKER_PB2_627, &r);
  test_eq_size(r.searched, 20);
  test_eq_size(r.reads, 20);
  test_eq_str(r.value, "E");
  test_eq_str(r.reference_value, "E");
  /* on the third one, which has no anchor */
  marker_span_t on_broken = {0, (long)len - 1};
  breaks.covered = &on_broken;
  marker_counts_clear(&c);
  for (size_t i = 0; i < 20; i++)
    marker_read_sites(anchors, chosen, 2, &breaks, PB2_627E, len, 0.2, &c);
  marker_result_of(&c, MARKER_PB2_627, &r);
  test_eq_size(r.reads, 20);
  marker_anchors_delete(anchors);
  reference_index_delete(ix);
}

/* a reference chosen without the anchor of a marker, alone allowed for
   its segment: the marker is read with the anchor of the reference of
   the segment which has it and the most votes */
static void test_anchor_of_another_reference(void) {
  static char shifted[512], broken[512];
  char prefix[151];
  for (size_t i = 0; i < 150; i++)
    prefix[i] = "ACGT"[(i * 7 + i / 5) % 4];
  prefix[150] = '\0';
  snprintf(shifted, sizeof(shifted), "%s%s", prefix, PB2_627K);
  snprintf(broken, sizeof(broken), "%s%s%s", PB2_HEAD "GAA",
           "GCTGCTGCTGCTGCTGCTGCTGCT", PB2_TAIL);
  const char *seqs[3] = {broken, PB2_627E, shifted};
  fasta_record_t recs[3];
  for (size_t i = 0; i < 3; i++)
    recs[i] = (fasta_record_t){(char *)"ref", (char *)DESC_PB2,
                               (char *)seqs[i], strlen(seqs[i])};
  fasta_t fa = {recs, 3};
  reference_index_t *ix = reference_index_new(&fa);
  marker_anchors_t *anchors = marker_anchors_new(&fa, ix, 0.2, NULL);
  const bool allowed[3] = {true, false, false};
  const bool chosen_refs[3] = {true, false, false};
  const size_t votes[3] = {90, 3, 7};
  const marker_reference_t *chosen[MARKER_N_MARKERS];
  marker_anchors_chosen(anchors, allowed, chosen_refs, votes, chosen);
  test_assert(chosen[MARKER_PB2_627] == marker_anchors_of(anchors, 2,
                                                          MARKER_PB2_627));
  /* without votes, the first one which has it */
  marker_anchors_chosen(anchors, allowed, chosen_refs, NULL, chosen);
  test_assert(chosen[MARKER_PB2_627] == marker_anchors_of(anchors, 1,
                                                          MARKER_PB2_627));
  /* no reference chosen for the segment: none */
  const bool none[3] = {false, false, false};
  marker_anchors_chosen(anchors, allowed, none, votes, chosen);
  test_assert(chosen[MARKER_PB2_627] == NULL);
  marker_anchors_delete(anchors);
  reference_index_delete(ix);
}

/* the anchor taken from another reference is of the type of influenza
   of the reference chosen: an A reference takes that of an A one, a B
   reference that of a B one and never that of an A one */
static void test_anchor_of_the_same_type(void) {
  static char shifted[512], broken[512];
  char prefix[151];
  for (size_t i = 0; i < 150; i++)
    prefix[i] = "ACGT"[(i * 7 + i / 5) % 4];
  prefix[150] = '\0';
  snprintf(shifted, sizeof(shifted), "%s%s", prefix, PB2_627K);
  snprintf(broken, sizeof(broken), "%s%s%s", PB2_HEAD "GAA",
           "GCTGCTGCTGCTGCTGCTGCTGCT", PB2_TAIL);
  /* A without the anchor, A with it, B without it, B with it */
  const char *seqs[4] = {broken, PB2_627E, broken, shifted};
  const char *descs[4] = {DESC_PB2, DESC_PB2, DESC_PB2_B, DESC_PB2_B};
  fasta_record_t recs[4];
  for (size_t i = 0; i < 4; i++)
    recs[i] = (fasta_record_t){(char *)"ref", (char *)descs[i],
                               (char *)seqs[i], strlen(seqs[i])};
  const size_t votes[4] = {90, 3, 80, 50};
  const marker_reference_t *chosen[MARKER_N_MARKERS];
  fasta_t fa = {recs, 4};
  reference_index_t *ix = reference_index_new(&fa);
  marker_anchors_t *anchors = marker_anchors_new(&fa, ix, 0.2, NULL);
  /* A chosen: the A reference, though the B one has more votes */
  const bool a[4] = {true, false, false, false};
  marker_anchors_chosen(anchors, a, a, votes, chosen);
  test_assert(chosen[MARKER_PB2_627] == marker_anchors_of(anchors, 1,
                                                          MARKER_PB2_627));
  /* B chosen: the B reference */
  const bool b[4] = {false, false, true, false};
  marker_anchors_chosen(anchors, b, b, votes, chosen);
  test_assert(chosen[MARKER_PB2_627] == marker_anchors_of(anchors, 3,
                                                          MARKER_PB2_627));
  marker_anchors_delete(anchors);
  reference_index_delete(ix);
  /* B chosen, no B reference with the anchor: none, not the A one */
  fasta_t fa3 = {recs, 3};
  ix = reference_index_new(&fa3);
  anchors = marker_anchors_new(&fa3, ix, 0.2, NULL);
  test_assert(marker_anchors_of(anchors, 1, MARKER_PB2_627) != NULL);
  marker_anchors_chosen(anchors, b, b, votes, chosen);
  test_assert(chosen[MARKER_PB2_627] == NULL);
  marker_anchors_delete(anchors);
  reference_index_delete(ix);
}

static void test_cleavage_references(void) {
  /* the second HA reference is the one chosen, though the first comes
     first; the third is an HA reference without the fusion peptide */
  const char *seqs[4] = {
    HA_HEAD HA_SITE_LP HA_FUSION_2 HA_TAIL,
    HA_HEAD HA_SITE_HP HA_FUSION_1 HA_TAIL,
    HA_HEAD HA_SITE_HP HA_TAIL,
    PB2_627E};
  const char *ha = "Influenza A virus (A/test/2020(H5N1)) segment 4 "
                   "hemagglutinin (HA) gene, complete cds";
  fasta_record_t recs[4];
  for (size_t i = 0; i < 4; i++)
    recs[i] = (fasta_record_t){(char *)"ref", (char *)(i < 3 ? ha : DESC_PB2),
                               (char *)seqs[i], strlen(seqs[i])};
  fasta_t fa = {recs, 4};
  reference_index_t *ix = reference_index_new(&fa);
  cleavage_anchors_t *anchors = cleavage_anchors_new(&fa, ix, NULL);
  test_assert(anchors != NULL);
  const bool chosen_refs[4] = {false, true, false, false};
  const cleavage_reference_t *chosen =
      cleavage_anchors_chosen(anchors, NULL, chosen_refs);
  test_assert(chosen != NULL);
  /* the reads are compared with the site of the chosen reference */
  test_eq_str(chosen->aa, "MDVNPTLLFLKVRERRRKKR");
  /* a read on the first reference is searched with its own anchor,
     which the anchor of the chosen reference would not find */
  const cleavage_reference_t *site =
      cleavage_anchors_of_read(anchors, chosen, 0);
  test_assert(site != NULL && site != chosen);
  anchor_hit_t hit;
  test_assert(!anchor_find(&chosen->anchor, seqs[0], strlen(seqs[0]), 0.2,
                           &hit));
  test_assert(anchor_find(&site->anchor, seqs[0], strlen(seqs[0]), 0.2,
                          &hit));
  char window[CLEAVAGE_SITE_NT + 1];
  test_assert(anchor_bases_before(&hit, seqs[0], strlen(seqs[0]),
                                  CLEAVAGE_SITE_NT, window));
  test_eq_str(window, HA_HEAD HA_SITE_LP);
  /* one on the HA reference without an anchor, or not placed: the
     anchor of the chosen reference; one on another segment: none */
  test_assert(cleavage_anchors_of_read(anchors, chosen, 2) == chosen);
  test_assert(cleavage_anchors_of_read(anchors, chosen, -1) == chosen);
  test_assert(cleavage_anchors_of_read(anchors, chosen, 3) == NULL);
  cleavage_anchors_delete(anchors);
  reference_index_delete(ix);
}

/* the bases at the anchor of a read must still code for the fusion
   peptide, but for one residue; those of another gene near enough to the
   anchor do not */
static void test_window_codes_for_the_peptide(void) {
  /* GLFGAIAG, then the same with one residue changed (G to S at the
     fourth), then another gene's bases */
  test_assert(anchor_window_codes_for("GGACTGTTTGGGGCTATAGCAGGC", 24,
                                      "G..GAIAG"));
  test_assert(anchor_window_codes_for("GGACTGTTTAGCGCTATAGCAGGC", 24,
                                      "G..GAIAG"));
  test_assert(!anchor_window_codes_for("GCTTTGTCCAAAATGCCCTAAGTG", 24,
                                       "G..GAIAG"));
  test_assert(!anchor_window_codes_for("GGACTGTTTGGGGCTATAGC", 20,
                                       "G..GAIAG"));
}

void markers_references_test(void) {
  test_sibling_references();
  test_anchor_of_another_reference();
  test_anchor_of_the_same_type();
  test_cleavage_references();
  test_window_codes_for_the_peptide();
}
