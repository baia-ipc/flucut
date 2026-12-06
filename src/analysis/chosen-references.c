/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "chosen-references.h"
#include "test.h"

void chosen_references_init(chosen_references_t *self, size_t n) {
  assert(self != NULL);
  self->n = n;
  self->times = NULL;
}

void chosen_references_free(chosen_references_t *self) {
  if (self == NULL)
    return;
  free(self->times);
  self->times = NULL;
}

void chosen_references_clear(chosen_references_t *self) {
  assert(self != NULL);
  if (self->times != NULL)
    memset(self->times, 0, sizeof(size_t) * self->n);
}

/* the counts (allocated at the first sample) */
static size_t* times_of(chosen_references_t *self) {
  if (self->times == NULL)
    XCALLOC(self->times, self->n > 0 ? self->n : 1, sizeof(size_t));
  return self->times;
}

void chosen_references_add(chosen_references_t *self, const bool *chosen) {
  assert(self != NULL);
  if (chosen == NULL)
    return;
  for (size_t r = 0; r < self->n; r++)
    if (chosen[r])
      times_of(self)[r]++;
}

void chosen_references_merge(chosen_references_t *self,
    const chosen_references_t *other) {
  assert(self != NULL);
  assert(other != NULL);
  assert(self->n == other->n);
  if (other->times == NULL)
    return;
  for (size_t r = 0; r < self->n; r++)
    times_of(self)[r] += other->times[r];
}

size_t chosen_references_times(const chosen_references_t *self, size_t r) {
  assert(self != NULL);
  return self->times == NULL || r >= self->n ? 0 : self->times[r];
}

void chosen_references_save(const chosen_references_t *self, FILE *file) {
  assert(self != NULL);
  assert(file != NULL);
  for (size_t r = 0; r < self->n && self->times != NULL; r++)
    if (self->times[r] > 0)
      fprintf(file, "chosen %zu %zu\n", r, self->times[r]);
}

bool chosen_references_load_line(chosen_references_t *self,
    const char *line) {
  assert(self != NULL);
  size_t r, times;
  if (sscanf(line, "chosen %zu %zu", &r, &times) != 2 || r >= self->n)
    return false;
  times_of(self)[r] += times;
  return true;
}

void chosen_references_test(void) {
  chosen_references_t a, b;
  chosen_references_init(&a, 3);
  chosen_references_init(&b, 3);
  test_eq_size(chosen_references_times(&a, 1), 0);
  const bool one[] = {false, true, false}, two[] = {true, true, false};
  chosen_references_add(&a, one);
  chosen_references_add(&a, NULL);
  chosen_references_add(&b, two);
  chosen_references_merge(&a, &b);
  test_eq_size(chosen_references_times(&a, 0), 1);
  test_eq_size(chosen_references_times(&a, 1), 2);
  test_eq_size(chosen_references_times(&a, 2), 0);
  /* saved and loaded */
  char *buf = NULL;
  size_t size = 0;
  FILE *f = open_memstream(&buf, &size);
  chosen_references_save(&a, f);
  fclose(f);
  chosen_references_clear(&b);
  for (char *line = strtok(buf, "\n"); line != NULL;
       line = strtok(NULL, "\n"))
    test_assert(chosen_references_load_line(&b, line));
  free(buf);
  test_eq_size(chosen_references_times(&b, 0), 1);
  test_eq_size(chosen_references_times(&b, 1), 2);
  test_assert(!chosen_references_load_line(&b, "chosen 3 1"));
  test_assert(!chosen_references_load_line(&b, "cover 1 2 3"));
  chosen_references_free(&a);
  chosen_references_free(&b);
}
