/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include "alloc.h"
#include "file.h"
#include "html-report.h"
#include "json-report.h"
#include "run-report.h"
#include "sam-header.h"

struct run_report_t {
  const options_t *opts;
  const char *version;
  const scheme_t *scheme;
  const fasta_t *references;
  const report_setting_t *max_errors;
  const scheme_choice_t *scheme_choice;
  const struct platform_check_t *platform_check;
  char *command_line, *html_path, *dashboard_path, *json_path;
  /* the reload interval of the HTML while a run is in progress; adapted
     by the live mode (run_report_set_refresh) */
  long refresh;
  run_clock_t clock;       /* from the creation of the report */
};

const options_t* run_report_options(const run_report_t *self) {
  assert(self != NULL);
  return self->opts;
}

run_report_t* run_report_new(const options_t *opts, const char *version,
    const scheme_t *scheme, const fasta_t *references, int argc,
    char *argv[], Logger *logger) {
  assert(opts != NULL);
  assert(scheme != NULL);
  run_report_t *self;
  XCALLOC(self, 1, sizeof(run_report_t));
  self->opts = opts;
  self->version = version;
  self->scheme = scheme;
  self->references = references;
  /* (as in the @PG line of a BAM file) */
  self->command_line = sam_header_command_line(argc, argv);
  xmakedirs(opts->outdir, logger);
  self->html_path = path_join(opts->outdir, RUN_REPORT_HTML_FILE);
  self->dashboard_path = path_join(opts->outdir, RUN_REPORT_DASHBOARD_FILE);
  self->json_path = path_join(opts->outdir, RUN_REPORT_JSON_FILE);
  self->refresh = RUN_REPORT_REFRESH;
  run_clock_start(&self->clock);
  return self;
}

void run_report_set_max_errors(run_report_t *self,
    const report_setting_t *setting) {
  assert(self != NULL);
  self->max_errors = setting;
}

void run_report_set_scheme_choice(run_report_t *self,
    const scheme_choice_t *choice) {
  assert(self != NULL);
  self->scheme_choice = choice;
}

void run_report_set_platform_check(run_report_t *self,
    const struct platform_check_t *check) {
  assert(self != NULL);
  self->platform_check = check;
}

void run_report_set_refresh(run_report_t *self, long refresh) {
  assert(self != NULL);
  self->refresh = refresh;
}

void run_report_write(run_report_t *self,
    const report_section_t *sections, size_t n, const counter_t *total,
    bool running, Logger *logger) {
  assert(self != NULL);
  /* (in a run in progress, the load since the previous writing; at the
     end, that of the whole run) */
  run_resources_t resources;
  run_resources_measure(&self->clock, self->opts->threads, !running,
                        &resources);
  report_t r = {
    .version = self->version, .command_line = self->command_line,
    .options = self->opts, .scheme = self->scheme,
    .references = self->references, .sections = sections,
    .n_sections = n, .total = total, .max_errors = self->max_errors,
    .scheme_choice = self->scheme_choice,
    .platform_check = self->platform_check,
    .refresh = running ? self->refresh : 0, .running = running,
    .dashboard = true, .report_file = RUN_REPORT_HTML_FILE,
    .resources = &resources};
  /* the dashboard follows the run and stays, in its last state, as the
     dashboard of the finished run; the report is a separate page, written
     at the end */
  html_report_write(self->dashboard_path, &r, logger);
  if (!running) {
    r.dashboard = false;
    html_report_write(self->html_path, &r, logger);
  }
  json_report_write(self->json_path, &r, logger);
}

void run_report_announce_dashboard(const run_report_t *self, bool follows,
    Logger *logger) {
  assert(self != NULL);
  if (follows)
    lprintf(logger, LOG_SUCCESS, "Dashboard: %s (open it in a web browser "
            "to follow the run)\n", self->dashboard_path);
  else
    lprintf(logger, LOG_INFO, "Dashboard: %s (written at the end of the "
            "run: open it in a web browser to see the results)\n",
            self->dashboard_path);
}

void run_report_delete(run_report_t *self) {
  if (self == NULL)
    return;
  free(self->command_line);
  free(self->html_path);
  free(self->dashboard_path);
  free(self->json_path);
  free(self);
}
