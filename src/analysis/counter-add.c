/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "counter-add.h"
#include "counter-layout.h"
#include "logger.h"

/* count the internal site of an end at <hit> (<e>: COUNTER_LEFT or
   COUNTER_RIGHT), primed by the site primer <k> of that end */
static void count_site(counter_t *self, const reference_hit_t *hit,
    size_t e, size_t k) {
  size_t r = hit->ref_index;
  assert(r < self->refs->n_records);
  size_t len = self->refs->records[r].seq_len;
  long pos = hit->ref_start;
  if (pos < 0 || (size_t)pos >= len)
    return;
  ref_sites(self, r)[site_slot(self, e, k) * len + (size_t)pos]++;
}

/* count an end found (<e>: COUNTER_LEFT or COUNTER_RIGHT) */
static void count_end(counter_t *self, const amplicon_end_t *end,
    size_t e) {
  if (!end->found)
    return;
  self->reads.origin[e][end->origin]++;
  assert(end->variant < self->n_variants[e]);
  self->variants[e][end->variant]++;
  if (end->origin == ORIGIN_INTERNAL && end->ref.mapped &&
      self->refs != NULL)
    count_site(self, &end->ref, e, end->variant);
}

/* count a primer of the left end facing the layout at its right end: its
   internal site is one of the 3' end (COUNTER_RIGHT) */
static void count_facing(counter_t *self, const amplicon_facing_t *f) {
  if (!f->found)
    return;
  self->reads.facing[f->origin]++;
  if (f->origin == ORIGIN_INTERNAL && f->ref.mapped && self->refs != NULL)
    count_site(self, &f->ref, COUNTER_RIGHT,
               self->n_variants[COUNTER_RIGHT] + f->variant);
}

/* add the interval [from, to) of the reference <ref>, clamped to it, to
   the coverage of the category <cat> */
static void add_span(counter_t *self, size_t ref, size_t cat, long from,
    long to) {
  long len = (long)self->refs->records[ref].seq_len;
  if (from < 0) from = 0;
  if (to > len) to = len;
  if (from >= to)
    return;
  size_t *c = ref_cover(self, ref);
  c[COVER_IDX(0, cat, (size_t)from, (size_t)len)]++;
  c[COVER_IDX(1, cat, (size_t)to, (size_t)len)]++;
}

/* add the span of a located read to the coverage, by its class (see
   read-cover.h); of a read with an internal deletion, only the two
   flanks */
static void count_cover(counter_t *self, const read_cover_t *cover) {
  if (!cover->located)
    return;
  if (cover->cover == COVER_DELETION) {
    add_span(self, cover->ref, COVER_DELETION, cover->depth_from,
             cover->left_to);
    add_span(self, cover->ref, COVER_DELETION, cover->right_from,
             cover->depth_to);
    return;
  }
  add_span(self, cover->ref, cover->cover, cover->depth_from,
           cover->depth_to);
}

/* the length of the template of a complete amplicon, in its group (see
   counter_lengths()) */
static void count_length(counter_t *self, const amplicon_t *a) {
  if (!a->left.found || !a->right.found)
    return;
  long len = a->right.hit.start - a->left.hit.end - 1;
  if (len <= 0)
    return;
  size_t group = 0;
  if (self->refs != NULL) {
    group = self->refs->n_records;
    if (a->left.ref.mapped)
      group = a->left.ref.ref_index;
    else if (a->right.ref.mapped)
      group = a->right.ref.ref_index;
  }
  lengths_add(self->lengths, group, (size_t)len);
}

void counter_add_located_read(counter_t *self, const amplicon_t *a,
    size_t len, const read_cover_t *cover) {
  assert(self != NULL);
  assert(a != NULL);
  assert(cover != NULL);
  counter_reads_t *s = &self->reads;
  s->reads_in++;
  s->bases_in += len;
  size_t n_ends = amplicon_n_ends(a);
  s->n_ends[n_ends]++;
  if (a->strand == STRAND_MINUS)
    s->minus++;
  if (n_ends == 2 && amplicon_kept_length(a) == 0)
    s->dimers++;
  if (a->n_internal > 0)
    s->with_internal++;
  if (a->adapter_start.found)
    s->adapter_start++;
  if (a->adapter_end.found)
    s->adapter_end++;
  count_end(self, &a->left, COUNTER_LEFT);
  count_end(self, &a->right, COUNTER_RIGHT);
  count_facing(self, &a->facing);
  if (cover->located)
    s->placed++;
  count_cover(self, cover);
  count_length(self, a);
}

void counter_add_read(counter_t *self, const amplicon_t *a, size_t len) {
  assert(self != NULL);
  read_cover_t cover;
  read_cover_locate(self->refs, NULL, a, &cover);
  counter_add_located_read(self, a, len, &cover);
}

void counter_add_split(counter_t *self, size_t n_parts, size_t len,
    size_t parts_len) {
  assert(self != NULL);
  assert(n_parts > 1);
  assert(parts_len <= len);
  counter_reads_t *s = &self->reads;
  assert(s->reads_in >= n_parts);
  s->split++;
  s->reads_in -= n_parts - 1;
  s->bases_in += len - parts_len;
}

void counter_add_input(counter_t *self, size_t len, const char *qual,
    const char *title, size_t title_len) {
  assert(self != NULL);
  read_stats_add(self->stats, COUNTER_STATS_INPUT, len, qual);
  if (title != NULL)
    read_metadata_add_title(&self->metadata, title, title_len);
}

void counter_add_cut(counter_t *self) {
  assert(self != NULL);
  self->reads.cut++;
}

void counter_add_cut_again(counter_t *self) {
  assert(self != NULL);
  self->reads.cut_again++;
}

void counter_add_written(counter_t *self, size_t len, size_t category,
    const char *qual) {
  assert(category < READ_N_CATEGORIES);
  self->reads.written[category]++;
  self->reads.reads_out++;
  self->reads.bases_out += len;
  read_stats_add(self->stats, COUNTER_STATS_WRITTEN, len, qual);
}

void counter_set_cleavage_reference(counter_t *self, const char *aa,
    const char *fusion) {
  assert(self != NULL);
  cleavage_counts_set_reference(&self->cleavage, aa, fusion);
}

void counter_add_cleavage_fusion(counter_t *self, const char *nt) {
  assert(self != NULL);
  cleavage_counts_add_fusion(&self->cleavage, nt);
}

void counter_add_cleavage_wide(counter_t *self, const char *nt) {
  assert(self != NULL);
  cleavage_counts_add_wide(&self->cleavage, nt);
}

void counter_add_cleavage_searched(counter_t *self) {
  assert(self != NULL);
  cleavage_counts_searched(&self->cleavage);
}

void counter_add_cleavage(counter_t *self, const char *nt) {
  assert(self != NULL);
  cleavage_counts_add(&self->cleavage, nt);
}

void counter_add_cleavage_control(counter_t *self, size_t i,
    const char *nt) {
  assert(self != NULL);
  cleavage_counts_add_control(&self->cleavage, i, nt);
}

void counter_set_subtype_reads(counter_t *self,
    const subtype_reads_t *subtype_reads) {
  assert(self != NULL);
  self->subtype_reads = *subtype_reads;
}

void counter_add_chosen_references(counter_t *self, const bool *chosen) {
  assert(self != NULL);
  chosen_references_add(&self->chosen, chosen);
}


void counter_add_markers(counter_t *self, const marker_anchors_t *anchors,
    const marker_reference_t *const *chosen, long ref,
    const marker_breaks_t *breaks, const char *read, size_t len,
    double max_error_rate) {
  assert(self != NULL);
  marker_read_sites(anchors, chosen, ref, breaks, read, len, max_error_rate,
                    &self->markers);
}

void counter_add_too_short(counter_t *self) {
  self->reads.too_short++;
}

void counter_add_filtered(counter_t *self, size_t category) {
  assert(self != NULL);
  assert(category < READ_N_CATEGORIES);
  self->reads.filtered[category]++;
}

