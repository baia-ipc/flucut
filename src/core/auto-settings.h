/* (c) 2026 Giorgio Gonnella */

/*
   The automatic settings: -e auto, the errors allowed in
   a primer, decided from the error rate of the primer alignments in the
   first AUTO_MAX_ERRORS_READS reads of the first input file, before the
   trimming (in the live mode, at the first file ready). The decision and
   the measurement are kept, for the reports (HTML report, JSON summary).

   The error rate is that of the alignments of the primers found at the
   ends of the reads with AUTO_MAX_ERRORS_LOW (errors over aligned read
   bases). The errors allowed are then AUTO_MAX_ERRORS_LOW, or
   AUTO_MAX_ERRORS_HIGH from a rate of AUTO_MAX_ERRORS_HIGH_RATE: on reads
   simulated with mean error rates of 1, 2, 4, 8 and 12%
   (the step errors of benchmark/trimmers/run.sh), whose measured rates
   were 0.9, 1.7, 3.0, 5.0 and 6.3%, 0.2 (2 errors in Uni12) left few
   primer bases up to 4%, while at 8 and 12% 0.3 (3 errors) left 4
   times fewer primer bases and 2 to 4 times fewer bases of the internal
   priming site than 0.2, at the cost of 3 times more template bases
   removed.

   With -p illumina the errors allowed are AUTO_MAX_ERRORS_ILLUMINA, and
   nothing is measured. The rule is one for the error rates of Nanopore
   reads, and on reads of fragments the measurement is not one of the
   reads: few of them start at an amplicon end, so most primers found
   are chance matches of a part of a primer at a read start, with many
   errors. On four public Illumina runs of influenza B (paired reads of
   fragmented amplicons, of which about 0.15% start at a segment
   terminus) it measured 7 to 11% in each of the eight files and allowed
   30%, which put a primer at the left end of 27 to 32% of the reads.
   The value was chosen on the first 200,000 reads of those runs and of
   an influenza A run (SRR34913296; studies/primer_error_allowance):
   from 20% to 15%, 5 to 6 times fewer reads were written
   as internally primed (influenza B 2.4-4.9% to 0.5-0.8%, influenza A
   1.6% to 0.6%), while the primer was still found in 98.6 to 100% of
   the reads which begin with a conserved terminus; 10% removed at most
   0.06 points more, and 5% missed the primer in 2 to 4% of those reads.
*/

#ifndef AUTO_SETTINGS_H
#define AUTO_SETTINGS_H

#include <stddef.h>
#include "logger.h"
#include "options.h"
#include "report.h"
#include "trimmer.h"
#include "virus.h"

#define AUTO_MAX_ERRORS_READS 1000
/* (the help text of -e, in options.c, states these three values) */
#define AUTO_MAX_ERRORS_LOW 0.2
#define AUTO_MAX_ERRORS_HIGH 0.3
#define AUTO_MAX_ERRORS_HIGH_RATE 0.04
#define AUTO_MAX_ERRORS_ILLUMINA 0.15

typedef struct {
  /* -e: the value, and if automatic the measurement (see report.h) */
  report_setting_t max_errors;
  char *file;   /* the file of the measurement (owned) */
} auto_settings_t;

/* Initialize the settings from the options <opts> */
void auto_settings_init(auto_settings_t *self, const options_t *opts);

/* Whether a setting is still to be decided */
bool auto_settings_pending(const auto_settings_t *self);

/* The errors allowed in a primer for the error rate <error_rate> */
double auto_settings_max_errors(double error_rate);

/*
   The error rate of the primer alignments in the first <max_reads> reads
   of <file>, with the settings of <config> but AUTO_MAX_ERRORS_LOW errors
   allowed (see above); the number of reads used is stored in <n_reads>
*/
double auto_settings_error_rate(const trimmer_config_t *config,
    const char *file, size_t max_reads, size_t *n_reads, Logger *logger);

/*
   Decide the settings still to be decided from the first reads of <file>,
   and set them in <config> (the decisions are reported to <logger>)
*/
void auto_settings_decide(auto_settings_t *self, trimmer_config_t *config,
    const char *file, Logger *logger);

/* Free the memory */
void auto_settings_free(auto_settings_t *self);


#endif
