/* (c) 2026 Giorgio Gonnella */

/*
   The ends located from inside a read (see amplicon.h: "Ends located
   from inside"): an end with a primer whose own probe was not located is
   located by probes from further inside the read, up to
   AMPLICON_INNER_PROBES of them; failing that, by its own probe searched
   where the other end and the length of the template put it, in the
   references of the segment of the other end (reference-segment.h); a
   read neither of whose ends is located, by anchoring its template on
   one reference (reference-anchor.h). A step of the analysis of a read
   (amplicon-analyzer.h), after the part to keep is known; it does not
   change the trimming, and has no effect without references.
*/

#ifndef AMPLICON_INNER_H
#define AMPLICON_INNER_H

#include <stddef.h>
#include "amplicon.h"

/* Locate from inside the read <seq> (length <len>) the ends of <a> which
   were not located */
void amplicon_locate_inner_ends(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a);

#endif
