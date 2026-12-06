/* (c) 2026 Giorgio Gonnella */

/*
   What a searcher holds (primer-search.h), for the modules which search
   with it: primer-search.c and primer-search-end.c. Nothing else
   includes this file.
*/

#ifndef PRIMER_SEARCH_STATE_H
#define PRIMER_SEARCH_STATE_H

#include <stdbool.h>
#include <stddef.h>
#include "primer-search.h"

struct primer_search_t {
  char *padded;
  size_t padded_cap;
  /* the search at an end: whether two characters are equal (see
     IUPAC matching rules), the matrix of the dynamic programming, the
     primer and the read reversed (for the right end), the operations of
     the alignment path */
  bool eq[256][256];
  int *dp;
  size_t dp_cap;
  char *rev;
  size_t rev_cap;
  char *ops;
  size_t ops_cap;
};

/* The result of a search which found nothing */
static inline void not_found(primer_hit_t *hit) {
  hit->start = -1;
  hit->end = -1;
  hit->partial = false;
  hit->n_errors = -1;
  hit->terminus_start = -1;
  hit->terminus_end = -1;
  hit->terminus_errors = -1;
}

#endif
