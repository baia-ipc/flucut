/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "counter-layout.h"
#include "counter-save.h"
#include "logger.h"

/* the counts of counter_reads_t, in the order of the files of counts:
   14 single counts, n_ends, origin, facing, written, filtered */
#define N_SINGLE_COUNTS 14
#define N_READ_COUNTS (N_SINGLE_COUNTS + 3 + COUNTER_N_ENDS * 3 + 3 + \
                       2 * READ_N_CATEGORIES)

static void read_counts(counter_reads_t *r, size_t *out[N_READ_COUNTS]) {
  size_t *single[N_SINGLE_COUNTS] = {&r->reads_in, &r->bases_in,
      &r->reads_out, &r->bases_out, &r->too_short, &r->dimers, &r->minus,
      &r->with_internal, &r->split, &r->adapter_start, &r->adapter_end,
      &r->cut, &r->placed, &r->cut_again};
  size_t n = 0;
  for (size_t i = 0; i < N_SINGLE_COUNTS; i++)
    out[n++] = single[i];
  for (size_t i = 0; i < 3; i++)
    out[n++] = r->n_ends + i;
  for (size_t e = 0; e < COUNTER_N_ENDS; e++)
    for (size_t i = 0; i < 3; i++)
      out[n++] = r->origin[e] + i;
  for (size_t i = 0; i < 3; i++)
    out[n++] = r->facing + i;
  for (size_t k = 0; k < READ_N_CATEGORIES; k++)
    out[n++] = r->written + k;
  for (size_t k = 0; k < READ_N_CATEGORIES; k++)
    out[n++] = r->filtered + k;
  assert(n == N_READ_COUNTS);
}

#define COUNTS_HEADER "flucut-counts 10"

void counter_save(const counter_t *self, FILE *file) {
  assert(self != NULL);
  assert(file != NULL);
  fputs(COUNTS_HEADER "\nreads", file);
  counter_reads_t copy = self->reads;
  size_t *p[N_READ_COUNTS];
  read_counts(&copy, p);
  for (size_t i = 0; i < N_READ_COUNTS; i++)
    fprintf(file, " %zu", *p[i]);
  fputc('\n', file);
  for (size_t e = 0; e < COUNTER_N_ENDS; e++) {
    fprintf(file, "variants %zu %zu", e, self->n_variants[e]);
    for (size_t v = 0; v < self->n_variants[e]; v++)
      fprintf(file, " %zu", self->variants[e][v]);
    fputc('\n', file);
  }
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      if (self->sites[r] == NULL)
        continue;
      size_t len = self->refs->records[r].seq_len;
      for (size_t i = 0; i < n_site_slots(self) * len; i++)
        if (self->sites[r][i] > 0) {
          size_t slot = i / len, end = slot < self->n_variants[COUNTER_LEFT] ?
                        COUNTER_LEFT : COUNTER_RIGHT;
          size_t k = end == COUNTER_LEFT ? slot :
                     slot - self->n_variants[COUNTER_LEFT];
          fprintf(file, "site %zu %zu %zu %zu %zu\n", r, end, k, i % len,
                  self->sites[r][i]);
        }
    }
  if (self->refs != NULL)
    for (size_t r = 0; r < self->refs->n_records; r++) {
      if (self->cover[r] == NULL)
        continue;
      size_t len = self->refs->records[r].seq_len;
      for (size_t side = 0; side < 2; side++)
        for (size_t cat = 0; cat < COVER_N_CATEGORIES; cat++) {
          /* one line per reference, side and category, with the nonzero
             position:count pairs */
          bool any = false;
          for (size_t pos = 0; pos <= len; pos++) {
            size_t v = self->cover[r][COVER_IDX(side, cat, pos, len)];
            if (v == 0)
              continue;
            if (!any) {
              fprintf(file, "cover %zu %zu %zu", r, side, cat);
              any = true;
            }
            fprintf(file, " %zu:%zu", pos, v);
          }
          if (any)
            fputc('\n', file);
        }
    }
  for (size_t g = 0; g < lengths_n_groups(self->lengths); g++)
    for (size_t b = 0; b < LENGTHS_N_BINS; b++) {
      size_t n = lengths_count(self->lengths, g, b);
      if (n > 0)
        fprintf(file, "length %zu %zu %zu\n", g, b, n);
    }
  cleavage_counts_save(&self->cleavage, file);
  marker_counts_save(&self->markers, file);
  subtype_reads_save(&self->subtype_reads, file);
  chosen_references_save(&self->chosen, file);
  read_stats_save(self->stats, file);
  read_metadata_save(&self->metadata, file);
  fputs("end\n", file);
}

/* load a line of a file of counts (see counter_load()) */
static bool load_line(counter_t *self, char *line, bool *ended) {
  char *rest;
  if (strncmp(line, "reads", 5) == 0) {
    size_t *p[N_READ_COUNTS];
    read_counts(&self->reads, p);
    rest = line + 5;
    for (size_t i = 0; i < N_READ_COUNTS; i++) {
      char *end;
      unsigned long long v = strtoull(rest, &end, 10);
      if (end == rest)
        return false;
      *p[i] += (size_t)v;
      rest = end;
    }
    return true;
  }
  size_t a, b, c, d, e;
  int n;
  if (sscanf(line, "variants %zu %zu%n", &a, &b, &n) == 2) {
    if (a >= COUNTER_N_ENDS || b != self->n_variants[a])
      return false;
    rest = line + n;
    for (size_t v = 0; v < b; v++) {
      char *end;
      unsigned long long x = strtoull(rest, &end, 10);
      if (end == rest)
        return false;
      self->variants[a][v] += (size_t)x;
      rest = end;
    }
    return true;
  }
  if (sscanf(line, "site %zu %zu %zu %zu %zu", &a, &b, &c, &d, &e) == 5) {
    if (self->refs == NULL || a >= self->refs->n_records ||
        b >= COUNTER_N_ENDS || c >= n_site_primers(self, b) ||
        d >= self->refs->records[a].seq_len)
      return false;
    ref_sites(self, a)[site_slot(self, b, c) *
                       self->refs->records[a].seq_len + d] += e;
    return true;
  }
  if (sscanf(line, "cover %zu %zu %zu%n", &a, &b, &c, &n) == 3) {
    if (self->refs == NULL || a >= self->refs->n_records || b >= 2 ||
        c >= COVER_N_CATEGORIES)
      return false;
    size_t len = self->refs->records[a].seq_len;
    size_t *cov = ref_cover(self, a);
    rest = line + n;
    size_t pos, cnt;
    int m;
    while (sscanf(rest, " %zu:%zu%n", &pos, &cnt, &m) == 2) {
      if (pos > len)
        return false;
      cov[COVER_IDX(b, c, pos, len)] += cnt;
      rest += m;
    }
    return true;
  }
  if (sscanf(line, "length %zu %zu %zu", &a, &b, &c) == 3) {
    if (a >= lengths_n_groups(self->lengths) || b >= LENGTHS_N_BINS)
      return false;
    lengths_add_to_bin(self->lengths, a, b, c);
    return true;
  }
  if (strcmp(line, "end\n") == 0) {
    *ended = true;
    return true;
  }
  if (strncmp(line, "chosen ", 7) == 0)
    return chosen_references_load_line(&self->chosen, line);
  if (strncmp(line, "subtype", 7) == 0)
    return subtype_reads_load_line(&self->subtype_reads, line);
  if (strncmp(line, "cleavage", 8) == 0)
    return cleavage_counts_load_line(&self->cleavage, line);
  if (strncmp(line, "marker-", 7) == 0)
    return marker_counts_load_line(&self->markers, line);
  if (line[0] == 'r')
    return read_stats_load_line(self->stats, line);
  if (line[0] == 'm')
    return read_metadata_load_line(&self->metadata, line);
  return false;
}

bool counter_load(counter_t *self, FILE *file) {
  assert(self != NULL);
  assert(file != NULL);
  char *line = NULL;
  size_t cap = 0;
  bool ok = getline(&line, &cap, file) > 0 &&
            strcmp(line, COUNTS_HEADER "\n") == 0, ended = false;
  while (ok && !ended && getline(&line, &cap, file) > 0)
    ok = load_line(self, line, &ended);
  free(line);
  return ok && ended;
}
