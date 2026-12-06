/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <errno.h>
#include <glob.h>
#include <signal.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include "khash.h"
#include "alloc.h"
#include "auto-references.h"
#include "counter.h"
#include "counter-add.h"
#include "file.h"
#include "group-state.h"
#include "input-groups.h"
#include "live.h"
#include "read-outputs.h"
#include "reads-reader.h"
#include "report.h"
#include "results.h"
#include "strutils.h"
#include "worker.h"

/* the longest single sleep while waiting for the next scan (seconds),
   so that a signal (live_stop) is noticed quickly */
#define LIVE_SLEEP_STEP 0.1

KHASH_MAP_INIT_STR(strsize, long)

/* set by the signal handler (SIGINT, SIGTERM); file-level, as a signal
   handler can only communicate through such a variable (the only state
   of the module) */
static volatile sig_atomic_t live_stop = 0;

static void live_signal(int sig) {
  (void)sig;
  live_stop = 1;
}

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
  /* the types of influenza of those references: the primers searched
     in its reads (see auto_settings_reference_types) */
  virus_set_t virus;
} live_group_t;

static bool is_done(const live_group_t *st, const char *path) {
  return kh_get(strsize, st->done_set, path) != kh_end(st->done_set);
}

static long path_size(const char *path) {
  struct stat st;
  return stat(path, &st) == 0 ? (long)st.st_size : -1L;
}

/* warn (once) if a processed file was modified after its processing */
static void check_size(live_group_t *st, const char *path, Logger *logger) {
  khiter_t k = kh_get(strsize, st->done_set, path);
  assert(k != kh_end(st->done_set));
  long size = kh_value(st->done_set, k);
  if (size >= 0 && path_size(path) != size) {
    lprintf(logger, LOG_WARN, "%s was modified after being processed: "
            "the new reads are not processed (increase --min-age)\n",
            path);
    kh_value(st->done_set, k) = -1;
  }
}

static void add_done(live_group_t *st, const char *path, long size) {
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
static void save_state(const options_t *opts, const live_group_t *st,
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
    if (!is_done(st, files[i]))
      add_done(st, files[i], -1);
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

/* the live mode: the arguments of live_run() and its state */
typedef struct {
  options_t *opts;
  trimmer_config_t *config;
  platform_check_t *platform;
  auto_settings_t *autos;
  const scheme_t *scheme;
  const fasta_t *refs;
  run_report_t *report;
  Logger *logger;
  worker_t *workers;       /* NULL: not yet created (see get_workers()) */
  /* the references the workers classify the reads of the file being
     processed against (NULL: all), see process_file() */
  reference_selection_t *selection;
  live_group_t *groups;    /* the groups found until now */
  size_t n_groups;
  counter_t *file_counts;  /* the counts of the file being processed */
  bool ended;              /* the end of the run was found */
  long min_age;            /* minimum age of the files of the scan */
  size_t n_incomplete;     /* files incomplete at the end of the run */
  time_t last_new;         /* when the last file was processed */
  long refresh;            /* reload interval of the HTML (seconds), see
                              LIVE_REFRESH_MIN/MAX */
} live_t;

/* the HTML reloads itself faster while the run produces data and slower
   while it is quiet: on a scan that processed a file the interval is
   halved, on a quiet scan it is doubled, between these bounds (seconds) */
#define LIVE_REFRESH_MIN 1
#define LIVE_REFRESH_MAX RUN_REPORT_REFRESH

/* the state of the group <name>, created (and, with --resume, loaded) if
   new */
static live_group_t* get_group(live_t *w, const char *name) {
  const options_t *opts = w->opts;
  for (size_t i = 0; i < w->n_groups; i++)
    if (strcmp(w->groups[i].name, name) == 0)
      return w->groups + i;
  XREALLOC(w->groups, sizeof(live_group_t) * (w->n_groups + 1));
  live_group_t *st = w->groups + w->n_groups++;
  st->name = xstrdup(name);
  st->output = read_outputs_new(opts->outdir, name, opts->by_category,
                                opts->filtered);
  st->done = NULL;
  st->n_done = 0;
  st->done_cap = 0;
  st->done_set = kh_init(strsize);
  st->counts = counter_new(w->scheme, w->refs);
  st->references_chosen = false;   /* from its first file (process_file) */
  st->allowed = NULL;
  st->chosen = NULL;
  st->virus = VIRUS_SET_BOTH;
  if (opts->resume)
    load_state(opts, st, w->logger);
  if (st->n_done == 0)
    clear_group(opts, st, w->logger);
  return st;
}

/*
   a file is ready to be processed if it has not been modified for the
   minimum age, and its content is complete (for gzipped files: the gzip
   stream is not truncated; FASTQ: the last line is complete; BAM: the
   file ends with the BGZF end-of-file marker)
*/
static bool file_ready(const char *path, long min_age) {
  struct stat st;
  /* (an empty file is being created, e.g. by a copy) */
  if (stat(path, &st) != 0 || st.st_size == 0 ||
      difftime(time(NULL), st.st_mtime) < min_age)
    return false;
  return reads_reader_file_complete(path);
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
static bool run_ended(const options_t *opts) {
  for (size_t i = 0; i < opts->n_inputs; i++) {
    char *parent = strcat_alloc(opts->inputs[i], "/..");
    bool found = end_file_in(opts->inputs[i]) || end_file_in(parent);
    free(parent);
    if (found)
      return true;
  }
  return false;
}

/* write the tables and reports of the groups; <running>: before the end
   of the mode */
static void write_results(const live_t *w, bool running) {
  run_report_set_refresh(w->report, w->refresh);
  results_group_t *results;
  XMALLOC(results, sizeof(results_group_t) * (w->n_groups + 1));
  counter_t *total = counter_new(w->scheme, w->refs);
  for (size_t i = 0; i < w->n_groups; i++) {
    const live_group_t *st = w->groups + i;
    results[i] = (results_group_t){st->name, st->output->label, st->counts,
                                   st->n_done};
    counter_merge(total, st->counts);
  }
  results_write(w->opts->outdir, results, w->n_groups, total, w->refs,
                w->report, running, w->logger);
  counter_delete(total);
  free(results);
}

/* stop at SIGINT and SIGTERM (see live_stop) */
static void set_signals(Logger *logger) {
  struct sigaction sa;
  memset(&sa, 0, sizeof(sa));
  sa.sa_handler = live_signal;
  /* SA_RESETHAND: the handler is reset to the default action after the
     first signal, so that a second Ctrl-C kills the process, e.g. if
     the processing of a large file takes too long; the first one only
     sets live_stop (the outputs and reports are then completed) */
  /* (the cast: SA_RESETHAND is unsigned, e.g. 0x80000000) */
  sa.sa_flags = (int)SA_RESETHAND;
  LCHECK(sigaction(SIGINT, &sa, NULL) == 0 &&
         sigaction(SIGTERM, &sa, NULL) == 0, logger, "Setting the handler "
         "of SIGINT and SIGTERM failed, %s\n", strerror(errno));
}

/* the check of a platform given, then -e auto: decided from the first
   file ready (also if already processed, so that a resumed run uses the
   same) */
static void decide_auto(live_t *w, const char *path) {
  if ((!w->platform->pending && !auto_settings_pending(w->autos)) ||
      !file_ready(path, w->min_age))
    return;
  platform_check_decide(w->platform, w->opts, w->config, w->autos, path,
                        w->logger);
  auto_settings_decide(w->autos, w->config, path, w->logger);
}

/* the workers, created at the first file processed (after -e auto) */
static worker_t* get_workers(live_t *w) {
  if (w->workers == NULL) {
    XMALLOC(w->workers, sizeof(worker_t) * w->opts->threads);
    for (size_t t = 0; t < w->opts->threads; t++)
      worker_init(w->workers + t, w->config, w->opts->compress_level);
  }
  return w->workers;
}

/* process a new file <path> of size <size> of a group, appending to its
   output, and save its state, the tables and the reports */
static void process_file(live_t *w, live_group_t *st, const char *path,
    long size) {
  const options_t *opts = w->opts;
  counter_clear(w->file_counts);
  /* (the platform is checked and -e auto decided before the workers are
     created, also if the file became ready just after decide_auto()
     looked at it) */
  platform_check_decide(w->platform, w->opts, w->config, w->autos, path,
                        w->logger);
  auto_settings_decide(w->autos, w->config, path, w->logger);
  worker_t *workers = get_workers(w);
  /* each barcode is a different sample: classify it only against the
     reference of each segment closest to it (chosen from its first
     file; the workers are shared, so the restriction is set for each
     file by its group) */
  if (!st->references_chosen) {
    subtype_reads_t subtype_reads;
    st->allowed = auto_settings_choose_references(w->config, path,
        &st->virus, &subtype_reads, &st->chosen, w->logger);
    counter_set_subtype_reads(st->counts, &subtype_reads);
    /* (counts loaded with --resume already have them) */
    if (st->n_done == 0)
      counter_add_chosen_references(st->counts, st->chosen);
    st->references_chosen = true;
  }
  /* (built once for the workers, which share it) */
  reference_selection_t *previous = w->selection;
  w->selection = reference_selection_new(w->refs, st->allowed, st->chosen);
  for (size_t t = 0; t < opts->threads; t++) {
    worker_restrict_references(workers + t, w->selection);
    worker_restrict_virus(workers + t, st->virus);
  }
  reference_selection_delete(previous);
  read_outputs_open(st->output, st->n_done > 0, w->logger);
  worker_process_file(workers, opts->threads, path, st->output,
                      w->file_counts, w->logger);
  read_outputs_close(st->output, w->logger);
  counter_merge(st->counts, w->file_counts);
  add_done(st, path, size);
  save_state(opts, st, w->logger);
  const char *base = strrchr(path, '/');
  char *name = strcat_alloc(st->name, ": ");
  char *label = strcat_alloc(name, base == NULL ? path : base + 1);
  results_log_counts(label, counter_reads(w->file_counts), w->refs != NULL,
                     w->logger);
  free(label);
  free(name);
  write_results(w, true);
  w->last_new = time(NULL);
}

/* the files of a group found in a scan: the new ones which are ready are
   processed */
static void scan_group(live_t *w, const input_group_t *group) {
  live_group_t *st = get_group(w, group->name);
  for (size_t i = 0; i < group->n_files && !live_stop; i++) {
    const char *path = group->files[i];
    decide_auto(w, path);
    if (is_done(st, path)) {
      check_size(st, path, w->logger);
      continue;
    }
    /* the size is checked to be the same before and after file_ready():
       otherwise data were appended while checking that the content is
       complete; the size is that of the content processed (see
       check_size()) */
    long size = path_size(path);
    if (!file_ready(path, w->min_age) || path_size(path) != size) {
      w->n_incomplete += w->ended;
      continue;
    }
    process_file(w, st, path, size);
  }
}

/* scan the input directories; false if the mode must end */
static bool scan(live_t *w) {
  const options_t *opts = w->opts;
  /* the end of the run is checked before the scan, so that the files
     written before it are processed; then they are complete: no minimum
     age */
  w->ended = run_ended(opts);
  w->min_age = w->ended ? 0 : opts->live_min_age;
  size_t n_groups;
  input_group_t *groups = input_groups_new(opts->inputs, opts->n_inputs,
      &n_groups, true, false, w->logger);
  for (size_t g = 0; g < n_groups && !live_stop; g++)
    scan_group(w, groups + g);
  input_groups_delete(groups, n_groups);
  return !w->ended && !live_stop && (opts->live_timeout == 0 ||
      difftime(time(NULL), w->last_new) < opts->live_timeout);
}

/* log why the mode ended */
static void log_end(const live_t *w) {
  if (live_stop)
    lprintf(w->logger, LOG_SUCCESS, "Interrupted: stopped watching\n");
  else if (w->ended) {
    lprintf(w->logger, LOG_SUCCESS, "End of the run (" LIVE_END_FILES "): "
            "stopped watching\n");
    if (w->n_incomplete > 0)
      lprintf(w->logger, LOG_WARN, "%zu file%s incomplete at the end of the "
              "run, not processed\n", w->n_incomplete,
              w->n_incomplete > 1 ? "s were" : " was");
  } else
    lprintf(w->logger, LOG_SUCCESS, "No new files for %ld s: stopped "
            "watching\n", w->opts->live_timeout);
}

static void delete_groups(live_group_t *groups, size_t n_groups) {
  for (size_t i = 0; i < n_groups; i++) {
    for (size_t j = 0; j < groups[i].n_done; j++)
      free(groups[i].done[j]);
    free(groups[i].done);
    kh_destroy(strsize, groups[i].done_set);
    counter_delete(groups[i].counts);
    read_outputs_delete(groups[i].output);
    free(groups[i].allowed);
    free(groups[i].chosen);
    free(groups[i].name);
  }
  free(groups);
}

/* sleep <seconds>, in steps of at most LIVE_SLEEP_STEP, until a signal
   sets live_stop */
static void live_sleep(double seconds) {
  while (seconds > 0 && !live_stop) {
    double step = seconds < LIVE_SLEEP_STEP ? seconds : LIVE_SLEEP_STEP;
    struct timespec ts = {.tv_sec = (time_t)step,
                          .tv_nsec = (long)((step - (time_t)step) * 1e9)};
    nanosleep(&ts, NULL);
    seconds -= step;
  }
}

/* the first file of the input directories which is ready (newly
   allocated), NULL if none */
static char* first_ready_file(const options_t *opts, long min_age,
    Logger *logger) {
  size_t n_groups;
  input_group_t *groups = input_groups_new(opts->inputs, opts->n_inputs,
      &n_groups, true, false, logger);
  char *path = NULL;
  for (size_t g = 0; g < n_groups && path == NULL; g++)
    for (size_t i = 0; i < groups[g].n_files && path == NULL; i++)
      if (file_ready(groups[g].files[i], min_age))
        path = xstrdup(groups[g].files[i]);
  input_groups_delete(groups, n_groups);
  return path;
}

/* with -p auto the platform, and with -s auto the scheme: decided from
   the first file ready, waiting for one (the settings, the counts and the
   reports depend on them, so nothing is done before); without one before
   the end of the mode, they stay the defaults. A platform given is
   checked there too, if they wait, otherwise at the first file
   processed (it changes no setting). */
static void decide_from_first_file(options_t *opts,
    trimmer_config_t *config, platform_check_t *platform,
    auto_settings_t *autos, scheme_choice_t *choice, scheme_t *scheme,
    double interval, Logger *logger) {
  bool read_platform = platform->pending && platform->automatic;
  if (!read_platform && !choice->pending)
    return;
  lprintf(logger, LOG_PHASE, "Waiting for the first file, to %s%s%s\n",
          read_platform ? "read the platform (-p auto)" : "",
          read_platform && choice->pending ? " and " : "",
          choice->pending ? "choose the primer scheme (-s auto)" : "");
  time_t start = time(NULL);
  while (!live_stop) {
    bool ended = run_ended(opts);
    char *path = first_ready_file(opts, ended ? 0 : opts->live_min_age,
                                  logger);
    if (path != NULL) {
      platform_check_decide(platform, opts, config, autos, path, logger);
      if (choice->pending)
        scheme_choice_decide(choice, scheme, opts->virus, opts->window,
                             path, logger);
      free(path);
      return;
    }
    if (ended || (opts->live_timeout > 0 &&
                  difftime(time(NULL), start) >= opts->live_timeout))
      return;
    live_sleep(interval);
  }
}

void live_run(options_t *opts, trimmer_config_t *config,
    platform_check_t *platform, scheme_choice_t *choice,
    auto_settings_t *autos, scheme_t *scheme, const fasta_t *references,
    run_report_t *report, Logger *logger) {
  assert(opts != NULL);
  assert(config != NULL);
  assert(autos != NULL);
  set_signals(logger);
  xmakedirs(opts->outdir, logger);
  if (opts->live_timeout > 0)
    lprintf(logger, LOG_PHASE, "Watching the input directories (stop: end "
            "of the run (" LIVE_END_FILES "), %ld s without new files, "
            "or Ctrl-C)\n", opts->live_timeout);
  else
    lprintf(logger, LOG_PHASE, "Watching the input directories (stop: end "
            "of the run (" LIVE_END_FILES "), or Ctrl-C)\n");
  double interval = opts->live_timeout > 0 &&
                    opts->live_timeout < opts->live_scan_interval ?
                    (double)opts->live_timeout : opts->live_scan_interval;
  decide_from_first_file(opts, config, platform, autos, choice, scheme,
                         interval, logger);
  live_t w = {.opts = opts, .config = config, .platform = platform,
      .autos = autos,
      .scheme = scheme, .refs = references, .report = report,
      .logger = logger, .workers = NULL, .selection = NULL, .groups = NULL,
      .n_groups = 0,
      .file_counts = counter_new(scheme, references), .ended = false,
      .min_age = opts->live_min_age, .n_incomplete = 0,
      .last_new = time(NULL), .refresh = LIVE_REFRESH_MAX};
  /* the reports of a run in progress, before the first file */
  write_results(&w, true);
  run_report_announce_dashboard(report, logger);
  while (!live_stop) {
    time_t before = w.last_new;
    bool cont = scan(&w);
    /* adapt the reload interval: faster when the scan processed a file,
       slower when it did not (the HTML reloaded at the current interval
       picks up the new value) */
    bool changed = difftime(w.last_new, before) != 0.0;
    long prev = w.refresh;
    if (changed)
      w.refresh = w.refresh > LIVE_REFRESH_MIN ?
                  (w.refresh + 1) / 2 : LIVE_REFRESH_MIN;
    else if (w.refresh < LIVE_REFRESH_MAX)
      w.refresh = w.refresh * 2 < LIVE_REFRESH_MAX ?
                  w.refresh * 2 : LIVE_REFRESH_MAX;
    /* write the new interval into the HTML (and, when quiet, do it only
       while the interval is still changing, not once it has settled) */
    if (changed || w.refresh != prev)
      write_results(&w, true);
    if (!cont)
      break;
    live_sleep(interval);
  }
  log_end(&w);
  counter_delete(w.file_counts);
  write_results(&w, false);
  if (w.workers != NULL) {
    for (size_t t = 0; t < opts->threads; t++)
      worker_free(w.workers + t);
    free(w.workers);
  }
  reference_selection_delete(w.selection);
  delete_groups(w.groups, w.n_groups);
}
