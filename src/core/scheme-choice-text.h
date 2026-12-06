/* (c) 2026 Giorgio Gonnella */

/* The outcome of the choice of the primer scheme (scheme-choice.h) and
   what the reads say about an end, as names and text */

#ifndef SCHEME_CHOICE_TEXT_H
#define SCHEME_CHOICE_TEXT_H

#include <stddef.h>
#include "scheme-choice.h"

/* The name of an outcome, and of the state of an end (for the JSON
   summary) */
const char* scheme_choice_outcome_name(scheme_choice_outcome_t outcome);
const char* scheme_choice_end_state_name(scheme_end_state_t state);

/* What an outcome means, as text (for the log and the HTML report) */
const char* scheme_choice_outcome_text(scheme_choice_outcome_t outcome);

/* What the reads say about the end <e> (0: left, 1: right), as text */
void scheme_choice_end_text(const scheme_choice_t *self, size_t e,
    char *buf, size_t size);

#endif
