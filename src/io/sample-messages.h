/* (c) 2026 Giorgio Gonnella */

/*
   The few messages which tell what was found in a sample, for the
   people who follow a run in the terminal (verbose mode); everything
   else is in the dashboard (run-report.h). Two moments:
   - once the references of a sample are chosen from its first reads: the
     references of the HA and of the NA with their subtype;
   - at the end of the sample: its subtype and how many segments are
     complete, the haemagglutinin cleavage site, and the markers whose
     residue deserves attention.
*/

#ifndef SAMPLE_MESSAGES_H
#define SAMPLE_MESSAGES_H

#include <stdbool.h>
#include "counter.h"
#include "fasta.h"
#include "logger.h"
#include "options.h"
#include "reference-index.h"

/*
   Log the references chosen for the HA and the NA of the sample <name>,
   with their subtype and the number of references kept as close
   (<chosen> and <allowed>: one value for each reference of <index>, see
   auto_settings_choose_references(); <allowed> NULL: all; <chosen> NULL:
   none was decided, nothing is said)
*/
void sample_log_references(const char *name, const reference_index_t *index,
    const bool *chosen, const bool *allowed, Logger *logger);

/*
   Log what the reads of the sample <name> (counts <c>) say, for the
   references <refs> and the options <opts> of the run
*/
void sample_log_findings(const char *name, const counter_t *c,
    const fasta_t *refs, const options_t *opts, Logger *logger);

#endif
