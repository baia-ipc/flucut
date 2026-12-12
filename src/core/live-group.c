/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include "alloc.h"
#include "counter.h"
#include "group-state.h"
#include "live-files.h"
#include "live-group.h"
#include "strutils.h"

bool live_group_is_done(const live_group_t *st, const char *path) {
  return kh_get(strsize, st->done_set, path) != kh_end(st->done_set);
}

/* warn (once) if a processed file was modified after its processing */
void live_group_check_size(live_group_t *st, const char *path, Logger *logger) {
  khiter_t k = kh_get(strsize, st->done_set, path);
  assert(k != kh_end(st->done_set));
  long size = kh_value(st->done_set, k);
  if (size >= 0 && live_file_size(path) != size) {
    lprintf(logger, LOG_WARN, "%s was modified after being processed: "
            "the new reads are not processed (increase --min-age)\n",
            path);
    kh_value(st->done_set, k) = -1;
  }
}

void live_group_add_done(live_group_t *st, const char *path, long size) {
  if (st->n_done == st->done_cap) {
    st->done_cap = st->done_cap == 0 ? 64 : st->done_cap * 2;
    XREALLOC(st->done, sizeof(char *) * st->done_cap);
  }
  char *copy = xstrdup(path);
  st->done[st->n_done++] = copy;
  int ret;
  khiter_t k = kh_put(strsize, st->done_set, copy, &ret);
  if (ret == -1)
    fatal_printf("Failed allocating the processed files\n");
  kh_value(st->done_set, k) = size;
}

/* save the counts and the list of processed files of a group (for
   --resume, see group-state.h) */
void live_group_save(const options_t *opts, const live_group_t *st,
    Logger *logger) {
  group_state_save(opts->outdir, st->name, st->counts, st->done, st->n_done,
                   logger);
}

/* with --resume: read the list of processed files and the counts of a
   group, if available */
static void load_state(const options_t *opts, live_group_t *st,
    Logger *logger) {
  size_t n;
  char **files = group_state_load_files(opts->outdir, st->name, &n);
  if (files == NULL)
    return;
  for (size_t i = 0; i < n; i++)
    if (!live_group_is_done(st, files[i]))
      live_group_add_done(st, files[i], -1);
  group_state_free_files(files, n);
  if (!group_state_load_counts(opts->outdir, st->name, st->counts))
    lprintf(logger, LOG_WARN, "%s: the counts of the files processed "
            "before resuming could not be read\n", st->name);
  lprintf(logger, LOG_INFO, "%s: %zu file%s processed before resuming\n",
          st->name, st->n_done, st->n_done == 1 ? "" : "s");
}

/* remove the output of a group and its state files (when it is processed
   from the beginning, as the output is then appended to) */
static void clear_group(const options_t *opts, const live_group_t *st,
    Logger *logger) {
  read_outputs_remove(st->output, logger);
  group_state_remove(opts->outdir, st->name, logger);
}


void live_group_init(live_group_t *st, const options_t *opts,
    const char *name, const scheme_t *scheme, const fasta_t *references,
    Logger *logger) {
  st->name = xstrdup(name);
  st->output = read_outputs_new(opts->outdir, name, opts->by_category,
                                opts->filtered);
  st->done = NULL;
  st->n_done = 0;
  st->done_cap = 0;
  st->done_set = kh_init(strsize);
  st->counts = counter_new(scheme, references);
  st->references_chosen = false;   /* from its first file (process_file) */
  st->allowed = NULL;
  st->chosen = NULL;
  st->votes = NULL;
  st->virus = VIRUS_SET_BOTH;
  st->kmers_only = false;
  if (opts->resume)
    load_state(opts, st, logger);
  if (st->n_done == 0)
    clear_group(opts, st, logger);
}

void live_group_free(live_group_t *st) {
  for (size_t j = 0; j < st->n_done; j++)
    free(st->done[j]);
  free(st->done);
  kh_destroy(strsize, st->done_set);
  counter_delete(st->counts);
  read_outputs_delete(st->output);
  free(st->allowed);
  free(st->chosen);
  free(st->votes);
  free(st->name);
}
