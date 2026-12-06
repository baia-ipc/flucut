/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include "alloc.h"
#include "amplicon.h"
#include "auto-settings.h"
#include "fastq-reader.h"
#include "numutils.h"
#include "reads-reader.h"
#include "reference.h"
#include "strutils.h"

void auto_settings_init(auto_settings_t *self, const options_t *opts) {
  assert(self != NULL);
  assert(opts != NULL);
  bool is_auto = opts->max_errors == OPTIONS_MAX_ERRORS_AUTO;
  /* Illumina reads: AUTO_MAX_ERRORS_ILLUMINA, not measured (see
     auto-settings.h) */
  bool automatic = is_auto && !opts->illumina;
  self->max_errors = (report_setting_t){.automatic = automatic,
      .pending = automatic,
      .value = !is_auto ? opts->max_errors :
               opts->illumina ? AUTO_MAX_ERRORS_ILLUMINA : AUTO_MAX_ERRORS_LOW,
      .measured = 0, .n_reads = 0, .file = NULL};
  self->file = NULL;
}

bool auto_settings_pending(const auto_settings_t *self) {
  assert(self != NULL);
  return self->max_errors.pending;
}

double auto_settings_max_errors(double error_rate) {
  return error_rate >= AUTO_MAX_ERRORS_HIGH_RATE ? AUTO_MAX_ERRORS_HIGH :
         AUTO_MAX_ERRORS_LOW;
}

/* add the errors and the aligned read bases of an end found */
/*
   Add the primer found at an end to the errors and the bases of the
   type of influenza that primer belongs to (<primers>: the primers of
   that end of the scheme)
*/
static void add_end(const amplicon_end_t *end, const primer_t *primers,
    size_t *errors, size_t *bases) {
  if (!end->found)
    return;
  virus_type_t virus = primers[end->variant].virus;
  errors[virus] += (size_t)end->hit.n_errors;
  bases[virus] += (size_t)(end->hit.end - end->hit.start + 1);
}

double auto_settings_error_rate(const trimmer_config_t *config,
    const char *file, size_t max_reads, size_t *n_reads, Logger *logger) {
  assert(config != NULL);
  assert(file != NULL);
  amplicon_analyzer_t *a = amplicon_analyzer_new(config->scheme,
      AUTO_MAX_ERRORS_LOW, config->policy, config->window);
  reads_reader_t *reader = reads_reader_new(file, logger);
  fastq_batch_t batch;
  fastq_batch_init(&batch);
  /* the errors and the aligned bases of each type of influenza: a
     scheme can hold the primers of both, and the type of the run is
     not known yet (the references say it only once a sample is read,
     see auto_settings_choose_references). The primers of the other
     type are not in the reads, so the few ends where one of them
     matches best match it with many errors; counting them with the
     rest would raise the rate measured, and the rate decides the
     errors allowed in a primer. The rate returned is therefore that of
     the type whose primers cover most of the read ends. */
  size_t n = 0, got, errors[VIRUS_N_TYPES] = {0};
  size_t bases[VIRUS_N_TYPES] = {0};
  while (n < max_reads &&
         (got = reads_reader_read_batch(reader, &batch, max_reads - n)) > 0) {
    for (size_t i = 0; i < got; i++) {
      const fastq_record_t *rec = batch.records + i;
      const amplicon_t *r = amplicon_analyzer_run(a,
          batch.data.s + rec->seq_from, rec->seq_len);
      add_end(&r->left, config->scheme->left, errors, bases);
      add_end(&r->right, config->scheme->right, errors, bases);
    }
    n += got;
  }
  fastq_batch_free(&batch);
  reads_reader_delete(reader);
  amplicon_analyzer_delete(a);
  if (n_reads != NULL)
    *n_reads = n;
  virus_type_t best = VIRUS_A;
  for (int virus = 1; virus < VIRUS_N_TYPES; virus++)
    if (bases[virus] > bases[best])
      best = (virus_type_t)virus;
  return bases[best] == 0 ? 0.0 :
         (double)errors[best] / (double)bases[best];
}

void auto_settings_decide(auto_settings_t *self, trimmer_config_t *config,
    const char *file, Logger *logger) {
  assert(self != NULL);
  assert(config != NULL);
  assert(file != NULL);
  if (!self->max_errors.pending)
    return;
  report_setting_t *s = &self->max_errors;
  s->measured = auto_settings_error_rate(config, file,
      AUTO_MAX_ERRORS_READS, &s->n_reads, logger);
  s->value = auto_settings_max_errors(s->measured);
  config->max_errors = s->value;
  free(self->file);
  self->file = xstrdup(file);
  s->file = self->file;
  s->pending = false;
  lprintf(logger, LOG_INFO, "Error rate of the primer alignments in the "
          "first %zu reads of %s: %s; errors in a primer: %g%% of its "
          "length (-e auto)\n", s->n_reads, file,
          fraction_percent_text(s->measured).s, 100 * s->value);
}

void auto_settings_free(auto_settings_t *self) {
  if (self == NULL)
    return;
  free(self->file);
  self->file = NULL;
  self->max_errors.file = NULL;
}
