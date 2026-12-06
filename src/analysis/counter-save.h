/* (c) 2026 Giorgio Gonnella */

/* Saving the counts of a counter (counter.h) to a file, and loading them */

#ifndef COUNTER_SAVE_H
#define COUNTER_SAVE_H

#include "counter.h"

/*
   Save the counts to <file> (text; for the resumption of a run in
   progress, see live.h), and load them, added to those of <self> (created
   with the same scheme and references); false if <file> is not a valid
   file of counts (then the counts of <self> are undefined)
*/
void counter_save(const counter_t *self, FILE *file);
bool counter_load(counter_t *self, FILE *file);

#endif
