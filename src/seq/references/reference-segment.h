/* (c) 2026 Giorgio Gonnella */

/*
   The references of one segment: those of the same segment and subtype
   which have both their conserved termini, so that a distance from their
   template bounds is one from the segment termini. A place found in one
   of them is taken to another one at the same distance from the template
   bound on its side; the indels between the references can shift it by
   a few bases, which a search near that place absorbs.
*/

#ifndef REFERENCE_SEGMENT_H
#define REFERENCE_SEGMENT_H

#include <stdbool.h>
#include <stddef.h>
#include "reference.h"

/* Whether the reference <other> is <ref> itself or another reference of
   its segment (see above) */
bool reference_set_same_segment(const reference_set_t *self, size_t ref,
    size_t other);

/* Where the mapped probe <hit> lies in the reference <ref> of the same
   segment: as far from the template bound on its side as in its own
   reference */
long reference_set_position_in(const reference_set_t *self,
    const reference_hit_t *hit, size_t ref);

#endif
