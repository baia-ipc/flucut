/* (c) 2026 Giorgio Gonnella */
/*
   The checks of a 3' end placed inside the segment: steps of the
   classification of the ends (amplicon-cut.h), at the 3' end only (a
   primer of the right end, or one of the left end facing the layout).

   The bases beside the primer. A read with an internal deletion can
   keep only a few bases of the segment beside its primer, its probe
   lying beyond the junction, where it places the end inside the
   segment; the probe, of 32 bases at 20% errors, places it even with a
   few bases beside the primer which are not the template there. The
   bases directly beside the primer decide: those of an end primed
   inside the segment are the template at the place found, those of a
   deletion read the template at the terminus. The flank at the terminus
   is the start of the probe whose alignment to the template from the
   terminus scores best (each base 1, each difference
   FLANK_DIFFERENCE_COST less), of at most FLANK_MAX bases. If it has
   FLANK_MIN or more bases, and at least FLANK_MARGIN fewer differences
   from the terminus than from the template at the place found (one
   read error alone does not decide), the end is terminal, and the read
   is cut at its junction as any read with an internal deletion
   (junction.h). Otherwise the place found stands. An end whose bases
   fit neither is not left unlocated: the references differ from a
   sample by more than the errors of a read in places, so the bases of
   a true internal end can differ from the reference at its place.

   The genome further on. The bases after a primer are its tail, an
   adapter or nothing: never the genome beyond the place a few bases
   further on. A read which has a stretch of FURTHER_WINDOW bases after
   the match which is found in the genome beyond the place (within the
   bases of the match and those after it, plus FURTHER_SLACK) with at
   most FURTHER_MAX_EDITS differences runs on past the site, after a few
   bases which differ (an insertion of the sample, errors of the read),
   and has no primer there.
*/

#ifndef END_THREE_PRIME_H
#define END_THREE_PRIME_H

#include <stdbool.h>
#include <stddef.h>
#include "amplicon.h"
#include "reference.h"

#define FLANK_MIN 4
#define FLANK_MAX 12
#define FLANK_DIFFERENCE_COST 3
#define FLANK_MARGIN 2
#define FURTHER_WINDOW 16
#define FURTHER_SLACK 20
#define FURTHER_MAX_EDITS 2

/*
   The origin of a 3' end placed inside the segment by its probe <probe>
   (<len> bases, read from the primer into the template) at <hit>, by
   the bases beside the primer (see above): ORIGIN_TERMINAL (<hit> moved
   to the terminus) or ORIGIN_INTERNAL (the place stands)
*/
end_origin_t end_three_prime_beside_primer(const amplicon_analyzer_t *self,
    const char *probe, size_t len, reference_hit_t *hit);

/*
   Whether the bases after the match <hit> of <span> bases of a 3' end
   placed at <hit> are the genome further on (see above): <outside> (<n>
   bases) as for end_origin_not_primer(); if so, the match is not a
   primer
*/
bool end_three_prime_genome_further(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, const char *outside, size_t n,
    size_t span);

#endif
