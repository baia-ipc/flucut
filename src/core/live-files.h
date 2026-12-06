/* (c) 2026 Giorgio Gonnella */

/* The files of the live mode (live.h): whether a file is ready to be
   processed, and whether the run has ended */

#ifndef LIVE_FILES_H
#define LIVE_FILES_H

#include <stdbool.h>
#include "logger.h"
#include "options.h"

/* the size of a file, -1 if it cannot be read */
long live_file_size(const char *path);

/* whether the run has ended: a file LIVE_END_FILES in an input directory
   or in its parent (e.g. the run directory of fastq_pass) */
bool live_run_ended(const options_t *opts);

/*
   a file is ready to be processed if it has not been modified for the
   minimum age, and its content is complete (for gzipped files: the gzip
   stream is not truncated; FASTQ: the last line is complete; BAM: the
   file ends with the BGZF end-of-file marker)
*/
bool live_file_ready(const char *path, long min_age);

/* the first file of the input directories which is ready (newly
   allocated), NULL if none */
char* live_first_ready_file(const options_t *opts, long min_age,
    Logger *logger);

#endif
