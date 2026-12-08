/* (c) 2026 Giorgio Gonnella */

/*
   The references a sample is classified against: whether each reference
   of a set is used, and the k-mer index of the used ones alone (see
   reference-index.h), so that the seeded search of a probe costs in
   proportion to them, not to the whole set.

   A selection is built once for a sample and shared, read-only, by the
   searchers of all threads (reference_set_restrict).
*/

#ifndef REFERENCE_SELECTION_H
#define REFERENCE_SELECTION_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "fasta.h"
#include "kmer-index.h"

typedef struct reference_selection_t reference_selection_t;

/* The references of <fasta> which are <allowed> (one value for each
   record, copied), and of them those <chosen> for their segment (one
   value for each record, copied; NULL: none, see
   auto_settings_choose_references()), with the <votes> of each record
   (copied; NULL: none); <fasta> must exist as long as
   the selection is used. NULL if <allowed> is NULL or <fasta> is NULL
   or empty (all references are used) */
reference_selection_t* reference_selection_new(const fasta_t *fasta,
    const bool *allowed, const bool *chosen, const size_t *votes);

/* Whether each reference is used (one value for each record); NULL for
   a NULL selection */
const bool* reference_selection_allowed(const reference_selection_t *self);

/* Whether each reference is the one chosen for its segment (one value
   for each record); NULL for a NULL selection */
const bool* reference_selection_chosen(const reference_selection_t *self);

/* The votes of each reference in the choice (one value for each
   record); NULL for a NULL selection or if none were given */
const size_t* reference_selection_votes(const reference_selection_t *self);

/* The k-mer index of the references used; its sequence numbers are
   turned into those of the whole set by reference_selection_record() */
const kmer_index_t* reference_selection_kmers(
    const reference_selection_t *self);

/* The record of the whole set which is the sequence <i> of the index of
   the references used */
uint32_t reference_selection_record(const reference_selection_t *self,
    uint32_t i);

/* Delete (NULL is accepted) */
void reference_selection_delete(reference_selection_t *self);

#endif
