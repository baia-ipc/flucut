/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "alloc.h"
#include "file.h"
#include "input-groups.h"
#include "read-outputs.h"
#include "strbuf.h"
#include "strutils.h"
#include "test.h"

/* the path <outdir>/<group>.<middle>.fastq.gz */
static char* category_path(const char *outdir, const char *group,
    const char *middle) {
  strbuf_t name;
  strbuf_init(&name);
  strbuf_append_str(&name, group);
  strbuf_append_char(&name, '.');
  strbuf_append_str(&name, middle);
  strbuf_append_char(&name, '\0');
  char *path = input_group_output_path(outdir, name.s);
  strbuf_free(&name);
  return path;
}

const char* reads_action_name(reads_action_t action) {
  static const char *const names[] = {"keep", "cut", "filter"};
  assert(action <= READS_FILTER);
  return names[action];
}

bool reads_action_parse(const char *name, bool cut, reads_action_t *action) {
  assert(name != NULL);
  assert(action != NULL);
  for (reads_action_t a = READS_KEEP; a <= READS_FILTER; a++)
    if (strcmp(name, reads_action_name(a)) == 0 && (cut || a != READS_CUT)) {
      *action = a;
      return true;
    }
  return false;
}

const char* unplaced_action_name(unplaced_action_t action) {
  static const char *const names[] = {"keep", "filter", "filter-amplicon",
                                      "filter-fragment"};
  assert(action <= UNPLACED_FILTER_FRAGMENT);
  return names[action];
}

bool unplaced_action_parse(const char *name, unplaced_action_t *action) {
  assert(name != NULL);
  assert(action != NULL);
  for (unplaced_action_t a = UNPLACED_KEEP; a <= UNPLACED_FILTER_FRAGMENT;
       a++)
    if (strcmp(name, unplaced_action_name(a)) == 0) {
      *action = a;
      return true;
    }
  return false;
}

void unplaced_action_apply(unplaced_action_t action, bool *filtered) {
  assert(filtered != NULL);
  if (action == UNPLACED_FILTER || action == UNPLACED_FILTER_AMPLICON)
    filtered[READ_CATEGORY_UNPLACED_AMPLICON] = true;
  if (action == UNPLACED_FILTER || action == UNPLACED_FILTER_FRAGMENT)
    filtered[READ_CATEGORY_UNPLACED_FRAGMENT] = true;
}

/* the names of the categories with a file as {full,internal_5p,...} */
static char* category_names(const char *const *paths) {
  strbuf_t names;
  strbuf_init(&names);
  for (size_t k = 0; k < READ_N_CATEGORIES; k++) {
    if (paths[k] == NULL)
      continue;
    strbuf_append_char(&names, names.len == 0 ? '{' : ',');
    strbuf_append_str(&names, read_category_name(k));
  }
  strbuf_append_char(&names, '}');
  strbuf_append_char(&names, '\0');
  char *result = xstrdup(names.s);
  strbuf_free(&names);
  return result;
}

read_outputs_t* read_outputs_new(const char *outdir, const char *group,
    bool by_category, const bool *filtered) {
  assert(outdir != NULL);
  assert(group != NULL);
  read_outputs_t *self;
  XCALLOC(self, 1, sizeof(read_outputs_t));
  if (!by_category) {
    self->n = 1;
    self->paths[0] = input_group_output_path(outdir, group);
    self->label = xstrdup(self->paths[0]);
    return self;
  }
  self->n = READ_N_CATEGORIES;
  for (size_t k = 0; k < self->n; k++)
    if (filtered == NULL || !filtered[k])
      self->paths[k] = category_path(outdir, group, read_category_name(k));
  char *names = category_names((const char *const *)self->paths);
  self->label = category_path(outdir, group, names);
  free(names);
  return self;
}

void read_outputs_open(read_outputs_t *self, bool append, Logger *logger) {
  assert(self != NULL);
  for (size_t k = 0; k < self->n; k++) {
    assert(self->files[k] == NULL);
    if (self->paths[k] != NULL)
      self->files[k] = xfopen(self->paths[k], NULL, append ? "ab" : "wb",
                              "trimmed reads", logger);
  }
}

void read_outputs_write(read_outputs_t *self, size_t k, const char *data,
    size_t len, Logger *logger) {
  assert(self != NULL);
  assert(k < self->n);
  if (len == 0)
    return;
  assert(self->files[k] != NULL);
  LCHECK(fwrite(data, 1, len, self->files[k]) == len, logger,
         "%s: write error\n", self->paths[k]);
}

/* a gzip member without data: header, an empty final block, the CRC and
   the length (both 0) */
static const unsigned char empty_gzip[] = {
    0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0};

void read_outputs_close(read_outputs_t *self, Logger *logger) {
  assert(self != NULL);
  for (size_t k = 0; k < self->n; k++) {
    FILE *f = self->files[k];
    if (f == NULL)
      continue;
    /* (a file without any byte is not a gzip file) */
    LCHECK(fseek(f, 0, SEEK_END) == 0 && (ftell(f) != 0 ||
           fwrite(empty_gzip, 1, sizeof(empty_gzip), f) ==
           sizeof(empty_gzip)), logger, "%s: write error\n",
           self->paths[k]);
    xfclose(&self->files[k], logger);
  }
}

void read_outputs_remove(const read_outputs_t *self, Logger *logger) {
  assert(self != NULL);
  for (size_t k = 0; k < self->n; k++)
    LCHECK(self->paths[k] == NULL || unlink(self->paths[k]) == 0 ||
           errno == ENOENT, logger,
           "Deleting file '%s' failed, %s\n", self->paths[k],
           strerror(errno));
}

bool read_outputs_has_path(const read_outputs_t *self, const char *path) {
  assert(self != NULL);
  for (size_t k = 0; k < self->n; k++)
    if (self->paths[k] != NULL && strcmp(self->paths[k], path) == 0)
      return true;
  return false;
}

void read_outputs_delete(read_outputs_t *self) {
  if (self == NULL)
    return;
  for (size_t k = 0; k < self->n; k++) {
    assert(self->files[k] == NULL);
    free(self->paths[k]);
  }
  free(self->label);
  free(self);
}

/* --- unit tests --- */

/* the size of the file <path>, -1 if it does not exist */
static long test_size(const char *path) {
  FILE *f = fopen(path, "rb");
  if (f == NULL)
    return -1;
  fseek(f, 0, SEEK_END);
  long size = ftell(f);
  fclose(f);
  return size;
}

void read_outputs_test(const char *tmpdir) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  /* one file */
  read_outputs_t *o = read_outputs_new("out", "bc01", false, NULL);
  test_eq_size(o->n, 1);
  test_eq_str(o->paths[0], "out/bc01.fastq.gz");
  test_eq_str(o->label, "out/bc01.fastq.gz");
  test_assert(read_outputs_has_path(o, "out/bc01.fastq.gz"));
  test_assert(!read_outputs_has_path(o, "out/bc01.terminal_5p.fastq.gz"));
  read_outputs_delete(o);
  /* a file for each category: all created, written, appended to and
     removed */
  o = read_outputs_new(tmpdir, "bc01", true, NULL);
  test_eq_size(o->n, READ_N_CATEGORIES);
  test_assert(strstr(o->paths[READ_CATEGORY_TERMINAL_5P],
                     "/bc01.terminal_5p.fastq.gz") != NULL);
  test_assert(strstr(o->paths[READ_CATEGORY_INTERNAL_3P],
                     "/bc01.internal_3p.fastq.gz") != NULL);
  test_assert(strstr(o->paths[READ_CATEGORY_UNPLACED_AMPLICON],
                     "/bc01.unplaced_amplicon.fastq.gz") != NULL);
  test_assert(strstr(o->paths[READ_CATEGORY_UNPLACED_FRAGMENT],
                     "/bc01.unplaced_fragment.fastq.gz") != NULL);
  test_assert(strstr(o->label,
      "/bc01.{terminal_5p,internal_5p,internal_3p,deletion,fragment,"
      "unplaced_amplicon,unplaced_fragment}.fastq.gz") != NULL);
  test_assert(read_outputs_has_path(o, o->paths[READ_CATEGORY_DELETION]));
  read_outputs_open(o, false, logger);
  read_outputs_write(o, READ_CATEGORY_INTERNAL_5P, "abc", 3, logger);
  read_outputs_close(o, logger);
  test_eq_long(test_size(o->paths[READ_CATEGORY_INTERNAL_5P]), 3);
  /* (a file without reads: an empty gzip member, written once) */
  test_eq_long(test_size(o->paths[READ_CATEGORY_TERMINAL_5P]), 20);
  read_outputs_open(o, true, logger);
  read_outputs_write(o, READ_CATEGORY_INTERNAL_5P, "de", 2, logger);
  read_outputs_close(o, logger);
  test_eq_long(test_size(o->paths[READ_CATEGORY_INTERNAL_5P]), 5);
  test_eq_long(test_size(o->paths[READ_CATEGORY_TERMINAL_5P]), 20);
  read_outputs_remove(o, logger);
  test_eq_long(test_size(o->paths[READ_CATEGORY_INTERNAL_5P]), -1);
  read_outputs_remove(o, logger);   /* (already removed) */
  read_outputs_delete(o);
  /* a category filtered out: no file */
  bool filtered[READ_N_CATEGORIES] = {false};
  filtered[READ_CATEGORY_DELETION] = true;
  o = read_outputs_new(tmpdir, "bc01", true, filtered);
  test_assert(o->paths[READ_CATEGORY_DELETION] == NULL);
  test_assert(strstr(o->label,
      "/bc01.{terminal_5p,internal_5p,internal_3p,fragment,unplaced_amplicon,"
      "unplaced_fragment}.fastq.gz") != NULL);
  read_outputs_open(o, false, logger);
  read_outputs_write(o, READ_CATEGORY_DELETION, "", 0, logger);
  read_outputs_close(o, logger);
  test_eq_long(test_size(o->paths[READ_CATEGORY_TERMINAL_5P]), 20);
  read_outputs_remove(o, logger);
  read_outputs_delete(o);
  /* the actions on the reads */
  reads_action_t action;
  test_assert(reads_action_parse("cut", true, &action));
  test_eq_size(action, READS_CUT);
  test_assert(reads_action_parse("filter", false, &action));
  test_eq_size(action, READS_FILTER);
  test_assert(!reads_action_parse("cut", false, &action));
  test_assert(!reads_action_parse("drop", true, &action));
  test_eq_str(reads_action_name(READS_KEEP), "keep");
  /* the actions on the reads placed on no segment */
  unplaced_action_t ua;
  test_assert(unplaced_action_parse("filter-fragment", &ua));
  test_eq_size(ua, UNPLACED_FILTER_FRAGMENT);
  test_assert(!unplaced_action_parse("cut", &ua));
  test_eq_str(unplaced_action_name(UNPLACED_FILTER_AMPLICON),
              "filter-amplicon");
  bool by_action[READ_N_CATEGORIES] = {false};
  unplaced_action_apply(UNPLACED_KEEP, by_action);
  for (size_t k = 0; k < READ_N_CATEGORIES; k++)
    test_assert(!by_action[k]);
  unplaced_action_apply(UNPLACED_FILTER_AMPLICON, by_action);
  test_assert(by_action[READ_CATEGORY_UNPLACED_AMPLICON]);
  test_assert(!by_action[READ_CATEGORY_UNPLACED_FRAGMENT]);
  unplaced_action_apply(UNPLACED_FILTER, by_action);
  test_assert(by_action[READ_CATEGORY_UNPLACED_FRAGMENT]);
  test_assert(!by_action[READ_CATEGORY_TERMINAL_5P]);
  delete_logger(logger);
}
