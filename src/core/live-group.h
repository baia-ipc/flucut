/* (c) 2026 Giorgio Gonnella */

/* The state of a group of input files in the live mode (live.h): the
   files processed, the counts and the references chosen for it, saved to
   continue a run (--resume) */

#ifndef LIVE_GROUP_H
#define LIVE_GROUP_H

#include <stdbool.h>
#include <stddef.h>
#include "khash.h"
#include "counter.h"
#include "fasta.h"
#include "logger.h"
#include "options.h"
#include "read-outputs.h"
#include "scheme.h"
#include "virus.h"

KHASH_MAP_INIT_STR(strsize, long)

/* state of a group in the live mode */
typedef struct {
  char *name;
  read_outputs_t *output;  /* its output files */
  char **done;             /* the files processed, in processing order */
  size_t n_done, done_cap;
  khash_t(strsize) *done_set;   /* file sizes (-1: unknown/warned) */
  counter_t *counts;
  /* the references chosen for it (see process_file): whether they were
     chosen yet, and whether each is considered (NULL: all) */
  bool references_chosen;
  bool *allowed;
  /* (and whether each is the one chosen for its segment) */
  bool *chosen;
  /* (and the votes of each in the choice; NULL: not known, as for a
     group resumed) */
  size_t *votes;
  /* the types of influenza of those references: the primers searched
     in its reads (see auto_settings_reference_types) */
  virus_set_t virus;
  /* whether its read ends are located by their k-mers only (see
     auto_settings_kmers_only) */
  bool kmers_only;
} live_group_t;

/*
   Initialize the group <name>, with its output files and counts for the
   <scheme> and the <references> (NULL: none); with --resume the files
   processed and the counts of the group are loaded, if saved, and
   otherwise (or if it has no file processed) its output and state files
   are removed, as it is processed from the beginning
*/
void live_group_init(live_group_t *st, const options_t *opts,
    const char *name, const scheme_t *scheme, const fasta_t *references,
    Logger *logger);

/* Free the memory of a group */
void live_group_free(live_group_t *st);

/* Whether the file <path> was processed */
bool live_group_is_done(const live_group_t *st, const char *path);

/* Warn (once) if a file processed was modified after its processing */
void live_group_check_size(live_group_t *st, const char *path,
    Logger *logger);

/* Add the file <path> of size <size> (-1: unknown) to those processed */
void live_group_add_done(live_group_t *st, const char *path, long size);

/* Save the counts and the list of processed files of a group (for
   --resume, see group-state.h) */
void live_group_save(const options_t *opts, const live_group_t *st,
    Logger *logger);

#endif
