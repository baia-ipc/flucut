/* (c) 2026 Giorgio Gonnella */

#include <glob.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <time.h>
#include "alloc.h"
#include "input-groups.h"
#include "live-files.h"
#include "live.h"
#include "reads-reader.h"
#include "strutils.h"

/* the size of a file, -1 if it cannot be read */
long live_file_size(const char *path) {
  struct stat st;
  return stat(path, &st) == 0 ? (long)st.st_size : -1L;
}

/* whether a file of the end of the run (LIVE_END_FILES) is in <dir> */
static bool end_file_in(const char *dir) {
  char *pattern = strcat_alloc(dir, "/" LIVE_END_FILES);
  glob_t g;
  bool found = glob(pattern, 0, NULL, &g) == 0 && g.gl_pathc > 0;
  globfree(&g);
  free(pattern);
  return found;
}

/* whether the run has ended: a file LIVE_END_FILES in an input directory
   or in its parent (e.g. the run directory of fastq_pass) */
bool live_run_ended(const options_t *opts) {
  for (size_t i = 0; i < opts->n_inputs; i++) {
    char *parent = strcat_alloc(opts->inputs[i], "/..");
    bool found = end_file_in(opts->inputs[i]) || end_file_in(parent);
    free(parent);
    if (found)
      return true;
  }
  return false;
}

/*
   a file is ready to be processed if it has not been modified for the
   minimum age, and its content is complete (for gzipped files: the gzip
   stream is not truncated; FASTQ: the last line is complete; BAM: the
   file ends with the BGZF end-of-file marker)
*/
bool live_file_ready(const char *path, long min_age) {
  struct stat st;
  /* (an empty file is being created, e.g. by a copy) */
  if (stat(path, &st) != 0 || st.st_size == 0 ||
      difftime(time(NULL), st.st_mtime) < min_age)
    return false;
  return reads_reader_file_complete(path);
}

/* the first file of the input directories which is ready (newly
   allocated), NULL if none */
char* live_first_ready_file(const options_t *opts, long min_age,
    Logger *logger) {
  size_t n_groups;
  input_group_t *groups = input_groups_new(opts->inputs, opts->n_inputs,
      &n_groups, true, false, logger);
  char *path = NULL;
  for (size_t g = 0; g < n_groups && path == NULL; g++)
    for (size_t i = 0; i < groups[g].n_files && path == NULL; i++)
      if (live_file_ready(groups[g].files[i], min_age))
        path = xstrdup(groups[g].files[i]);
  input_groups_delete(groups, n_groups);
  return path;
}
