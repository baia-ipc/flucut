/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "counter-add.h"
#include "logger.h"
#include "qc-summary.h"
#include "reference.h"
#include "reference-subtype.h"
#include "report.h"
#include "test.h"

void qc_subtype(virus_type_t virus, const char *ha, const char *na,
    char *buf) {
  buf[0] = '\0';
  if (virus == VIRUS_B) {
    /* the lineage of a sample of influenza B is that of its HA, or
       that of its NA where the HA was not found; the references whose
       lineage is not known are named "B" (see reference.h) */
    const char *lineage = ha[0] != '\0' ? ha : na;
    if (lineage[0] == '\0' || strcmp(lineage, "B") == 0)
      snprintf(buf, QC_SUBTYPE_SIZE, "B");
    else
      snprintf(buf, QC_SUBTYPE_SIZE, "B/%s", lineage);
    return;
  }
  /* the H of "H5N1", and its N */
  const char *h_end = strchr(ha, 'N'), *n_start = strchr(na, 'N');
  if (h_end == NULL && n_start == NULL)
    return;
  snprintf(buf, QC_SUBTYPE_SIZE, "%.*s%s",
           h_end == NULL ? 2 : (int)(h_end - ha), h_end == NULL ? "H?" : ha,
           n_start == NULL ? "N?" : n_start);
}

static int size_cmp(const void *a, const void *b) {
  size_t x = *(const size_t *)a, y = *(const size_t *)b;
  return x < y ? -1 : x > y;
}

/* the depth of the references of one segment row, summed */
typedef struct {
  size_t *total, *full;    /* by position of the row's reference */
  double sum, internal, internal_3p, deletion, minus, stranded;
  size_t complete, short_complete;
} row_sums_t;

/*
   Add the reads of the reference <ref> to <sums>, whose positions are
   those of a reference of <len> bases: its position p is the position
   p * (its length) / <len> of <ref>. The references of a segment are
   all of its whole length and differ by a few bases (a stalk deletion,
   a longer cleavage site), so a position is placed within those few
   bases, as the coverage itself is reconstructed from where the read
   ends lie (counter.h). <depth> has room for the length of <ref>.
*/
static void add_reference(const fasta_t *refs, const counter_t *c,
    size_t ref, size_t len, size_t *depth, row_sums_t *sums) {
  size_t ref_len = refs->records[ref].seq_len;
  for (size_t cat = 0; cat < COVER_N_CATEGORIES; cat++) {
    counter_coverage(c, ref, cat, depth);
    double cat_sum = 0;
    bool is_full = cat == COVER_TERMINAL_PLUS || cat == COVER_TERMINAL_MINUS;
    for (size_t p = 0; p < ref_len; p++)
      cat_sum += (double)depth[p];
    for (size_t p = 0; p < len && ref_len > 0; p++) {
      size_t d = depth[p * ref_len / len];
      sums->total[p] += d;
      if (is_full)
        sums->full[p] += d;
    }
    sums->sum += cat_sum;
    if (cat == COVER_INTERNAL_5P_PLUS || cat == COVER_INTERNAL_5P_MINUS)
      sums->internal += cat_sum;
    else if (cat == COVER_INTERNAL_3P_PLUS || cat == COVER_INTERNAL_3P_MINUS)
      sums->internal_3p += cat_sum;
    else if (cat == COVER_DELETION)
      sums->deletion += cat_sum;
    if (cat == COVER_TERMINAL_MINUS || cat == COVER_INTERNAL_5P_MINUS ||
        cat == COVER_INTERNAL_3P_MINUS)
      sums->minus += cat_sum;
    if (cat <= COVER_INTERNAL_3P_MINUS)
      sums->stranded += cat_sum;
  }
  report_lengths_t lengths;
  report_lengths(refs, c, ref, &lengths);
  sums->complete += lengths.summary.total;
  sums->short_complete += lengths.summary.short_count;
}

void qc_references(const fasta_t *refs, const counter_t *c,
    const size_t *list, size_t n, size_t ref, qc_segment_t *q) {
  const fasta_record_t *record = refs->records + ref;
  size_t len = record->seq_len;
  memset(q, 0, sizeof(qc_segment_t));
  q->found = true;
  q->ref = ref;
  q->n_refs = n;
  q->ref_len = len;
  q->virus = record->description == NULL ? VIRUS_A :
             virus_type_of_description(record->description);
  if (!reference_description_subtype(record->description, q->subtype,
                                     QC_SUBTYPE_SIZE))
    q->subtype[0] = '\0';
  size_t longest = 1;
  for (size_t i = 0; i < n; i++)
    if (refs->records[list[i]].seq_len > longest)
      longest = refs->records[list[i]].seq_len;
  size_t *depth;
  row_sums_t sums = {0};
  XMALLOC(depth, sizeof(size_t) * longest);
  XCALLOC(sums.total, len > 0 ? len : 1, sizeof(size_t));
  XCALLOC(sums.full, len > 0 ? len : 1, sizeof(size_t));
  for (size_t i = 0; i < n; i++)
    add_reference(refs, c, list[i], len, depth, &sums);
  size_t covered = 0, well = 0;
  for (size_t p = 0; p < len; p++) {
    if (sums.total[p] > 0)
      covered++;
    if (sums.total[p] >= QC_MIN_DEPTH)
      well++;
  }
  if (len > 0) {
    qsort(sums.total, len, sizeof(size_t), size_cmp);
    q->median_depth = sums.total[len / 2];
    qsort(sums.full, len, sizeof(size_t), size_cmp);
    q->median_terminal_5p_depth = sums.full[len / 2];
  }
  q->bases = sums.sum;
  q->minus = sums.stranded > 0 ? sums.minus / sums.stranded : 0;
  free(depth);
  free(sums.total);
  free(sums.full);
  if (len > 0) {
    q->mean_depth = sums.sum / (double)len;
    q->covered = (double)covered / (double)len;
    q->well_covered = (double)well / (double)len;
  }
  q->status = q->well_covered >= QC_COMPLETE_FRACTION ?
              QC_SEGMENT_COMPLETE : q->well_covered < QC_LOW_FRACTION ?
              QC_SEGMENT_LOW : QC_SEGMENT_PARTIAL;
  if (sums.sum > 0) {
    q->internal_5p = sums.internal / sums.sum;
    q->internal_3p = sums.internal_3p / sums.sum;
    q->deletion = sums.deletion / sums.sum;
  }
  q->complete = sums.complete;
  q->short_complete = sums.short_complete;
}

void qc_reference(const fasta_t *refs, const counter_t *c, size_t ref,
    qc_segment_t *q) {
  qc_references(refs, c, &ref, 1, ref, q);
}

bool qc_has_shares(const qc_segment_t *q) {
  return q->found && q->mean_depth >= QC_MIN_SHARE_DEPTH;
}

bool qc_expects(const qc_summary_t *self, int segment) {
  return self->only_segment == 0 || self->only_segment == segment;
}

/* the state of the sample with the counts <reads>, from that of its
   segments expected */
static void set_status(qc_summary_t *out, const counter_reads_t *reads) {
  size_t n_missing = 0;
  for (int s = 1; s <= SEGMENTS_N; s++) {
    if (!qc_expects(out, s))
      continue;
    out->n_expected++;
    if (out->segments[s].status == QC_SEGMENT_COMPLETE)
      out->n_complete++;
    else if (!out->segments[s].found)
      n_missing++;
  }
  size_t ends = 0, unknown = 0;
  for (size_t e = 0; e < COUNTER_N_ENDS; e++) {
    unknown += reads->origin[e][ORIGIN_UNKNOWN];
    ends += reads->origin[e][ORIGIN_UNKNOWN] +
            reads->origin[e][ORIGIN_TERMINAL] +
            reads->origin[e][ORIGIN_INTERNAL];
  }
  out->not_located = ends > 0 ? (double)unknown / (double)ends : 0;
  out->status = out->n_complete == out->n_expected ? QC_SAMPLE_COMPLETE :
                reads->reads_in < QC_FEW_READS ? QC_SAMPLE_FEW_READS :
                out->not_located >= QC_NOT_LOCATED ? QC_SAMPLE_NOT_LOCATED :
                n_missing > 0 ? QC_SAMPLE_INCOMPLETE : QC_SAMPLE_PARTIAL;
}

/* whether the reference <r>, of the segment <s>, is summed in the row
   of the segment whose reference is <row> (see qc_summary()) */
static bool same_row(const qc_segment_t *r, const qc_segment_t *row, int s) {
  if (r->virus != row->virus)
    return false;
  if (s == SEGMENT_HA || s == SEGMENT_NA)
    return strcmp(r->subtype, row->subtype) == 0;
  return true;
}

/* whether the reference <r> (<qr> alone) is a better reference for
   the row of its segment than <b> (<qb>), see summarize_segments() */
static bool better_row(const counter_t *c, size_t r, const qc_segment_t *qr,
    size_t b, const qc_segment_t *qb) {
  size_t chosen_r = counter_chosen_times(c, r);
  size_t chosen_b = counter_chosen_times(c, b);
  if (chosen_r != chosen_b)
    return chosen_r > chosen_b;
  if (qr->complete != qb->complete)
    return qr->complete > qb->complete;
  return qr->bases > qb->bases;
}

/* the row of each segment with reads in <c> into <out> (see
   qc_summary()) */
static void summarize_segments(const fasta_t *refs, const counter_t *c,
    qc_summary_t *out) {
  size_t n = refs->n_records;
  int *segment;
  qc_segment_t *each;
  size_t *list;
  XCALLOC(segment, n > 0 ? n : 1, sizeof(int));
  XMALLOC(each, sizeof(qc_segment_t) * (n > 0 ? n : 1));
  XMALLOC(list, sizeof(size_t) * (n > 0 ? n : 1));
  size_t row[SEGMENTS_N + 1];
  for (int s = 0; s <= SEGMENTS_N; s++)
    row[s] = SIZE_MAX;
  /* each reference on its own; the row's reference: the one chosen
     for the segment by most samples, then the one with most complete
     amplicons, then with most bases */
  for (size_t r = 0; r < n; r++) {
    const char *description = refs->records[r].description;
    int s = description == NULL ? 0 : segments_of_description(description);
    if (s == 0 || !counter_has_coverage(c, r))
      continue;
    segment[r] = s;
    qc_reference(refs, c, r, each + r);
    size_t b = row[s];
    if (b == SIZE_MAX || better_row(c, r, each + r, b, each + b))
      row[s] = r;
  }
  for (int s = 1; s <= SEGMENTS_N; s++) {
    if (row[s] == SIZE_MAX)
      continue;
    size_t k = 0;
    for (size_t r = 0; r < n; r++)
      if (segment[r] == s && same_row(each + r, each + row[s], s))
        list[k++] = r;
    qc_references(refs, c, list, k, row[s], out->segments + s);
  }
  free(segment);
  free(each);
  free(list);
}

void qc_summary(const fasta_t *refs, const counter_t *c, int only_segment,
    qc_summary_t *out) {
  assert(c != NULL);
  assert(out != NULL);
  memset(out, 0, sizeof(qc_summary_t));
  out->only_segment = only_segment;
  if (refs == NULL) {
    set_status(out, counter_reads(c));
    return;
  }
  summarize_segments(refs, c, out);
  const char *first = NULL;
  bool first_virus = true;
  for (int s = 1; s <= SEGMENTS_N; s++) {
    const qc_segment_t *q = out->segments + s;
    if (!q->found)
      continue;
    out->n_found++;
    /* the type of the sample is that of the references of its segments */
    if (first_virus) {
      out->virus = q->virus;
      first_virus = false;
    } else if (q->virus != out->virus) {
      out->mixed_virus = true;
    }
    if (q->subtype[0] == '\0')
      continue;
    if (first == NULL)
      first = q->subtype;
    else if (strcmp(first, q->subtype) != 0)
      out->mixed = true;
  }
  qc_subtype(out->virus,
             out->segments[SEGMENT_HA].found ?
             out->segments[SEGMENT_HA].subtype : "",
             out->segments[SEGMENT_NA].found ?
             out->segments[SEGMENT_NA].subtype : "",
             out->subtype);
  set_status(out, counter_reads(c));
}

/* add <n> full reads spanning the reference <ref> of 1000 bases */
static void add_full_reads(counter_t *c, size_t ref, size_t n) {
  amplicon_t a;
  memset(&a, 0, sizeof(a));
  a.strand = STRAND_PLUS;
  a.left.found = a.right.found = true;
  a.left.hit.end = 29;
  a.right.hit.start = 1030;
  a.keep_from = 30;
  a.keep_to = 1029;
  a.left.origin = a.right.origin = ORIGIN_TERMINAL;
  a.left.ref = (reference_hit_t){.mapped = true, .ref_index = ref,
                                 .ref_len = 1000, .ref_start = 0};
  a.right.ref = (reference_hit_t){.mapped = true, .ref_index = ref,
                                  .ref_len = 1000, .ref_start = 999};
  for (size_t i = 0; i < n; i++)
    counter_add_read(c, &a, 1060);
}

/* the reads of a segment placed on two of its references, both kept for
   the sample: the row of the segment counts them all, on the reference
   chosen for it, even where that one holds fewer of them */
static void test_two_references(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_t *sc = scheme_new_builtin("mbt", logger);
  static char seq[1001];
  memset(seq, 'A', 1000);
  char *desc = (char *)"Influenza A virus (A/test/2020(H5N1)) segment 5 "
                       "nucleoprotein (NP) gene, complete cds";
  fasta_record_t recs[2] = {{"np1", desc, seq, 1000},
                            {"np2", desc, seq, 1000}};
  fasta_t refs = {recs, 2};
  counter_t *c = counter_new(sc, &refs);
  const bool chosen[2] = {false, true};
  counter_add_chosen_references(c, chosen);
  add_full_reads(c, 0, 30);
  add_full_reads(c, 1, 25);
  qc_summary_t qc;
  qc_summary(&refs, c, 0, &qc);
  const qc_segment_t *np = qc.segments + 5;
  test_assert(np->found);
  test_eq_size(np->ref, 1);
  test_eq_size(np->n_refs, 2);
  test_eq_size(np->complete, 55);
  test_eq_size(np->median_terminal_5p_depth, 55);
  test_eq_size(np->status, QC_SEGMENT_COMPLETE);
  /* without a choice: the reference with most complete amplicons */
  counter_clear(c);
  add_full_reads(c, 0, 30);
  add_full_reads(c, 1, 25);
  qc_summary(&refs, c, 0, &qc);
  test_eq_size(qc.segments[5].ref, 0);
  test_eq_size(qc.segments[5].complete, 55);
  counter_delete(c);
  scheme_delete(sc);
  delete_logger(logger);
}

/* the reads of the HA placed on references of two subtypes: the row of
   the HA sums those of the subtype of its reference only */
static void test_two_subtypes(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_t *sc = scheme_new_builtin("mbt", logger);
  static char seq[1001];
  memset(seq, 'A', 1000);
  char *h5 = (char *)"Influenza A virus (A/test/2020(H5N1)) segment 4 "
                     "hemagglutinin (HA) gene, complete cds";
  char *h9 = (char *)"Influenza A virus (A/test/2020(H9N2)) segment 4 "
                     "hemagglutinin (HA) gene, complete cds";
  fasta_record_t recs[3] = {{"ha1", h5, seq, 1000}, {"ha2", h5, seq, 1000},
                            {"ha3", h9, seq, 1000}};
  fasta_t refs = {recs, 3};
  counter_t *c = counter_new(sc, &refs);
  add_full_reads(c, 0, 30);
  add_full_reads(c, 1, 25);
  add_full_reads(c, 2, 10);
  qc_summary_t qc;
  qc_summary(&refs, c, 0, &qc);
  const qc_segment_t *ha = qc.segments + 4;
  test_assert(ha->found);
  test_eq_size(ha->ref, 0);
  test_eq_size(ha->n_refs, 2);
  test_eq_size(ha->complete, 55);
  counter_delete(c);
  scheme_delete(sc);
  delete_logger(logger);
}

void qc_summary_test(void) {
  chosen_references_test();
  test_two_references();
  test_two_subtypes();
  char subtype[QC_SUBTYPE_SIZE];
  qc_subtype(VIRUS_A, "H5N1", "H5N1", subtype);
  test_eq_str(subtype, "H5N1");
  /* the HA and the NA closest to references of different subtypes */
  qc_subtype(VIRUS_A, "H5N1", "H7N9", subtype);
  test_eq_str(subtype, "H5N9");
  qc_subtype(VIRUS_A, "H10N8", "H3N2", subtype);
  test_eq_str(subtype, "H10N2");
  /* one of the two not found, or its reference without a subtype */
  qc_subtype(VIRUS_A, "H5N1", "", subtype);
  test_eq_str(subtype, "H5N?");
  qc_subtype(VIRUS_A, "", "H3N2", subtype);
  test_eq_str(subtype, "H?N2");
  qc_subtype(VIRUS_A, "", "", subtype);
  test_eq_str(subtype, "");
  /* influenza B: the lineage of the HA, or of the NA where the HA was
     not found; "B" where no lineage is known */
  qc_subtype(VIRUS_B, "Victoria", "Victoria", subtype);
  test_eq_str(subtype, "B/Victoria");
  qc_subtype(VIRUS_B, "", "Yamagata", subtype);
  test_eq_str(subtype, "B/Yamagata");
  qc_subtype(VIRUS_B, "B", "B", subtype);
  test_eq_str(subtype, "B");
  qc_subtype(VIRUS_B, "", "", subtype);
  test_eq_str(subtype, "B");
}
