/* (c) 2026 Giorgio Gonnella */

/*
   The references chosen for the segments of the samples counted.

   The reads of a sample are placed on the references kept for each of
   its segments, which can be several as close to it; of them, one is
   chosen for the segment (auto_settings_choose_references()). That one
   is the reference of the segment in the reports (qc-summary.h). The
   counts of several samples (all the samples of a run) keep how many
   of them chose each reference.
*/

#ifndef CHOSEN_REFERENCES_H
#define CHOSEN_REFERENCES_H

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

typedef struct {
  size_t n;          /* the references */
  size_t *times;     /* by reference: the samples which chose it (NULL:
                        none did) */
} chosen_references_t;

void chosen_references_init(chosen_references_t *self, size_t n);
void chosen_references_free(chosen_references_t *self);
void chosen_references_clear(chosen_references_t *self);

/* Count one sample which chose the references <chosen> (a value for
   each reference; NULL: none) */
void chosen_references_add(chosen_references_t *self, const bool *chosen);

/* Add the counts of <other> (of as many references) */
void chosen_references_merge(chosen_references_t *self,
    const chosen_references_t *other);

/* How many samples chose the reference <r> */
size_t chosen_references_times(const chosen_references_t *self, size_t r);

/* Save the counts in lines "chosen <reference> <times>", and load one
   such line (false if it is not one, or names no reference) */
void chosen_references_save(const chosen_references_t *self, FILE *file);
bool chosen_references_load_line(chosen_references_t *self,
    const char *line);

/* Unit tests */
void chosen_references_test(void);

#endif
