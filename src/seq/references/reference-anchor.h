/* (c) 2026 Giorgio Gonnella */

/*
   The anchor of a template in the references: where it lies, from the
   exact k-mers which pieces along it share with one reference.

   The probes of the two ends of a read are each located alone, with the
   error rate of the probes. A short amplicon whose two ends both fall
   where the sample differs from every reference (e.g. the first bases
   of the HA, in a lineage which no reference is close to) has neither
   located, though the read as a whole clearly belongs to a segment. The
   anchor fixes the reference and the place from the whole template: it
   is cut into pieces of REFERENCE_ANCHOR_PIECE bases, the k-mers of each
   piece (reference-index.h) give the places where the piece could lie,
   and each piece votes for the start of the template those places
   imply, on each strand of each reference. The anchor is the start with
   the votes of the most pieces, within REFERENCE_ANCHOR_BAND bases plus
   REFERENCE_ANCHOR_BAND_SHARE of the template (the indels of a read), if
   at least REFERENCE_ANCHOR_MIN_PIECES pieces, and at least a share
   REFERENCE_ANCHOR_MIN_SHARE of all of them, vote for it: a chance
   match of one probe is not enough, nor a few pieces of a read of
   another subtype (e.g. an H9 HA, about 60% identical to an H5 HA,
   whose pieces vote for the H5 HA where the two are conserved). A piece
   whose k-mers give more than REFERENCE_ANCHOR_MAX_PLACES places (low
   complexity) does not vote.

   The anchor gives places, not locations: the probe of each end is then
   searched there, with a higher error rate than a probe searched alone
   (amplicon-inner.h).
*/

#ifndef REFERENCE_ANCHOR_H
#define REFERENCE_ANCHOR_H

#include <stdbool.h>
#include <stddef.h>
#include "reference.h"

#define REFERENCE_ANCHOR_PIECE 32
#define REFERENCE_ANCHOR_MIN_PIECES 3
#ifndef REFERENCE_ANCHOR_MIN_SHARE
#define REFERENCE_ANCHOR_MIN_SHARE 0.5
#endif
#define REFERENCE_ANCHOR_BAND 16
#define REFERENCE_ANCHOR_BAND_SHARE 0.05
#define REFERENCE_ANCHOR_MAX_PLACES 64

typedef struct reference_anchor_t reference_anchor_t;

/* An anchor finder for the references <refs> (which must exist as long
   as it does); one per thread */
reference_anchor_t* reference_anchor_new(const reference_set_t *refs);

/*
   Anchor the template <seq> (<n> bases): if found, <start> is where its
   first base lies, as the location of a probe read from it inwards, and
   <end> where its last base lies, as the location of a probe read from
   it inwards (on the other strand), each estimated from the piece
   nearest to it; their n_errors is -1 (no alignment)
*/
bool reference_anchor_find(reference_anchor_t *self, const char *seq,
    size_t n, reference_hit_t *start, reference_hit_t *end);

/* Delete (NULL is accepted) */
void reference_anchor_delete(reference_anchor_t *self);

void reference_anchor_test(void);

#endif
