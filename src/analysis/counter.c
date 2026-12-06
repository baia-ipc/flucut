/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "counter-layout.h"
#include "logger.h"

size_t counter_n_length_groups(const fasta_t *references) {
  return references == NULL ? 1 : references->n_records + 1;
}

counter_t* counter_new(const scheme_t *scheme, const fasta_t *references) {
  assert(scheme != NULL);
  counter_t *self;
  XCALLOC(self, 1, sizeof(counter_t));
  self->n_variants[COUNTER_LEFT] = scheme->n_left;
  self->n_variants[COUNTER_RIGHT] = scheme->n_right;
  for (size_t e = 0; e < COUNTER_N_ENDS; e++)
    XCALLOC(self->variants[e], self->n_variants[e] + 1, sizeof(size_t));
  self->refs = references;
  if (references != NULL) {
    XCALLOC(self->sites, references->n_records + 1, sizeof(size_t *));
    XCALLOC(self->cover, references->n_records + 1, sizeof(size_t *));
  }
  self->lengths = lengths_new(counter_n_length_groups(references));
  chosen_references_init(&self->chosen,
                         references == NULL ? 0 : references->n_records);
  XCALLOC(self->stats, 1, sizeof(read_stats_t));
  static const char *const stats_names[COUNTER_STATS_N_SETS] = {
    "input", "written"};
  read_stats_init(self->stats, COUNTER_STATS_N_SETS, stats_names);
  return self;
}

void counter_delete(counter_t *self) {
  if (self == NULL)
    return;
  for (size_t e = 0; e < COUNTER_N_ENDS; e++)
    free(self->variants[e]);
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      free(self->sites[r]);
      free(self->cover[r]);
    }
  free(self->sites);
  free(self->cover);
  lengths_delete(self->lengths);
  chosen_references_free(&self->chosen);
  read_stats_free(self->stats);
  free(self->stats);
  free(self);
}

void counter_clear(counter_t *self) {
  assert(self != NULL);
  memset(&self->reads, 0, sizeof(counter_reads_t));
  for (size_t e = 0; e < COUNTER_N_ENDS; e++)
    memset(self->variants[e], 0, sizeof(size_t) * self->n_variants[e]);
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      if (self->sites[r] != NULL)
        memset(self->sites[r], 0, sizeof(size_t) * n_site_slots(self) *
               self->refs->records[r].seq_len);
      if (self->cover[r] != NULL)
        memset(self->cover[r], 0, sizeof(size_t) * 2 *
               COVER_SLOTS(self->refs->records[r].seq_len));
    }
  lengths_clear(self->lengths);
  read_stats_clear(self->stats);
  read_metadata_clear(&self->metadata);
  cleavage_counts_clear(&self->cleavage);
  marker_counts_clear(&self->markers);
  subtype_reads_clear(&self->subtype_reads);
  chosen_references_clear(&self->chosen);
}


void counter_merge(counter_t *self, const counter_t *other) {
  assert(self != NULL);
  assert(other != NULL);
  assert(self->refs == other->refs);
  counter_reads_t *s = &self->reads;
  const counter_reads_t *o = &other->reads;
  s->reads_in += o->reads_in;
  s->bases_in += o->bases_in;
  s->reads_out += o->reads_out;
  s->bases_out += o->bases_out;
  for (size_t k = 0; k < READ_N_CATEGORIES; k++) {
    s->written[k] += o->written[k];
    s->filtered[k] += o->filtered[k];
  }
  s->too_short += o->too_short;
  s->dimers += o->dimers;
  for (size_t i = 0; i < 3; i++)
    s->n_ends[i] += o->n_ends[i];
  s->minus += o->minus;
  s->with_internal += o->with_internal;
  s->split += o->split;
  s->cut += o->cut;
  s->cut_again += o->cut_again;
  s->adapter_start += o->adapter_start;
  s->adapter_end += o->adapter_end;
  s->placed += o->placed;
  for (size_t i = 0; i < 3; i++)
    s->facing[i] += o->facing[i];
  for (size_t e = 0; e < COUNTER_N_ENDS; e++) {
    for (size_t i = 0; i < 3; i++)
      s->origin[e][i] += o->origin[e][i];
    assert(self->n_variants[e] == other->n_variants[e]);
    for (size_t v = 0; v < self->n_variants[e]; v++)
      self->variants[e][v] += other->variants[e][v];
  }
  cleavage_counts_merge(&self->cleavage, &other->cleavage);
  marker_counts_merge(&self->markers, &other->markers);
  subtype_reads_merge(&self->subtype_reads, &other->subtype_reads);
  chosen_references_merge(&self->chosen, &other->chosen);
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      if (other->sites[r] == NULL)
        continue;
      size_t *dest = ref_sites(self, r);
      size_t n = n_site_slots(self) * self->refs->records[r].seq_len;
      for (size_t i = 0; i < n; i++)
        dest[i] += other->sites[r][i];
    }
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      if (other->cover[r] == NULL)
        continue;
      size_t *dest = ref_cover(self, r);
      size_t n = 2 * COVER_SLOTS(self->refs->records[r].seq_len);
      for (size_t i = 0; i < n; i++)
        dest[i] += other->cover[r][i];
    }
  lengths_add_all(self->lengths, other->lengths);
  read_stats_merge(self->stats, other->stats);
  read_metadata_merge(&self->metadata, &other->metadata);
}

size_t counter_chosen_times(const counter_t *self, size_t ref) {
  assert(self != NULL);
  return chosen_references_times(&self->chosen, ref);
}

const subtype_reads_t* counter_subtype_reads(const counter_t *self) {
  assert(self != NULL);
  return &self->subtype_reads;
}

const marker_counts_t* counter_markers(const counter_t *self) {
  assert(self != NULL);
  return &self->markers;
}

const cleavage_counts_t* counter_cleavage(const counter_t *self) {
  assert(self != NULL);
  return &self->cleavage;
}

const read_stats_t* counter_read_stats(const counter_t *self) {
  assert(self != NULL);
  return self->stats;
}

const read_metadata_t* counter_metadata(const counter_t *self) {
  assert(self != NULL);
  return &self->metadata;
}

size_t counter_reads_filtered(const counter_reads_t *reads) {
  assert(reads != NULL);
  size_t n = 0;
  for (size_t k = 0; k < READ_N_CATEGORIES; k++)
    n += reads->filtered[k];
  return n;
}

const counter_reads_t* counter_reads(const counter_t *self) {
  assert(self != NULL);
  return &self->reads;
}

size_t counter_n_variants(const counter_t *self, size_t end) {
  assert(end < COUNTER_N_ENDS);
  return self->n_variants[end];
}

size_t counter_primer(const counter_t *self, size_t end, size_t variant) {
  assert(end < COUNTER_N_ENDS);
  assert(variant < self->n_variants[end]);
  return self->variants[end][variant];
}

size_t counter_n_site_primers(const counter_t *self, size_t end) {
  assert(end < COUNTER_N_ENDS);
  return n_site_primers(self, end);
}

const size_t* counter_sites(const counter_t *self, size_t ref, size_t end,
    size_t primer) {
  assert(end < COUNTER_N_ENDS);
  if (self->refs == NULL)
    return NULL;
  assert(ref < self->refs->n_records);
  if (self->sites[ref] == NULL)
    return NULL;
  return self->sites[ref] +
         site_slot(self, end, primer) * self->refs->records[ref].seq_len;
}

bool counter_has_coverage(const counter_t *self, size_t ref) {
  assert(self != NULL);
  assert(self->refs != NULL && ref < self->refs->n_records);
  return self->cover[ref] != NULL;
}

size_t counter_coverage(const counter_t *self, size_t ref, size_t cat,
    size_t *out) {
  assert(self != NULL);
  assert(cat < COVER_N_CATEGORIES);
  assert(out != NULL);
  assert(self->refs != NULL && ref < self->refs->n_records);
  size_t len = self->refs->records[ref].seq_len;
  memset(out, 0, sizeof(size_t) * len);
  if (self->cover[ref] == NULL)
    return 0;
  const size_t *c = self->cover[ref];
  size_t running = 0, max = 0;
  for (size_t p = 0; p < len; p++) {
    running += c[COVER_IDX(0, cat, p, len)];
    running -= c[COVER_IDX(1, cat, p, len)];
    out[p] = running;
    if (running > max)
      max = running;
  }
  return max;
}

const lengths_t* counter_lengths(const counter_t *self) {
  return self->lengths;
}
