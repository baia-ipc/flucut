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
   (junction.h). One difference fewer is enough where the primer could
   hardly have primed at the place: where fewer than PLACE_LIKE_MIN of
   the PLACE_LIKE_BASES bases of the genome beyond the place are those
   beyond the terminus (the conserved terminus, which the primer
   copies), the place moved by up to PLACE_LIKE_SHIFT bases either way.
   A deletion read often keeps only four to ten bases of the terminus,
   and the bases at its far breakpoint can be those at the terminus but
   one, so that the place found fits them nearly as well; a true site of
   internal priming is a place the primer anneals to. Where the
   reference does not carry the terminus, the margin stays
   FLANK_MARGIN. Otherwise the place found stands. An end whose bases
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

   The read against the genome. A read which ends at a primer-like site
   of the genome, without a primer, carries the bases of the genome
   there; a primer which primed there writes its own bases over them. So
   the read bases of the match aligned to the conserved terminus (at
   least READ_GENOME_MIN_BASES) are compared, from the place outwards,
   with the terminus as the primer is ordered and with the genome beyond
   the place in the reference the end is placed on (as many bases plus
   READ_GENOME_EXTRA, the place moved by up to READ_GENOME_SHIFT bases
   either way for a place found a base or two off), both by edit
   distance with the outer end free (a primer cut short by the end of
   the read is compared over the bases it has). A read closer to the
   genome than to the primer by READ_GENOME_MARGIN or more has no primer
   there; a tie stands, as where the genome is the primer. A sample
   which differs from the reference at the site makes the read differ
   from the genome too, so the call then stands. Nor is the read compared
   where the genome differs from the terminus only in the length of runs
   of one base (TTTT for TTT; each run counted once in both): nanopore
   reads get those lengths wrong too often for one base to decide.
   READ_GENOME_WINDOW bounds the bases compared.

   Whether the read shows the primer at the place. An end which passes
   the checks above keeps its primer at the place only if the read shows
   that primer there, by two tests. The whole primer: the whole conserved
   terminus of the primer must be found, within WHOLE_MAX_EDITS edits, in
   the read bases beside the place (as many as the terminus has, plus
   WHOLE_BESIDE_EXTRA, and the first WHOLE_INTO_PROBE bases of the
   probe, for a place found a base or two off); terminus bases cut off
   by the end of the read count as edits. A few bases of a primer at the
   end of a read are found by chance in the genome of many places. The
   read against every reference: the sample often differs from the
   reference the end is placed on at the site, and is closer to another
   reference of the segment. So the read bases aligned to the terminus
   are compared, as above, with the genome at the place of the probe in
   each reference of the segment (end_origin_place_in()); the read must
   be strictly closer to the primer than to each of them. A tie does not
   show a primer, nor does a genome which differs from the terminus only
   in the length of runs of one base. Where either test fails, the
   primer is kept and removed whole, and the place of the end still
   places the read (its 5' end, cut and junction stay as they are), but
   its origin is not known: the end is not located. This is applied once
   the read is placed (end_three_prime_apply_place_unknown()), as the 5'
   end may be placed from the 3' end (end-origin.h).

   The genome a primer can prime. A primer primes where its 3' end
   anneals to the template: the genome beside the place, the
   SITE_END_BASES bases beyond it, is the 3' end of the primer at
   SITE_END_MIN_SAME or more of them. The place of the probe can be a
   few bases off, and the sample can differ from the references there,
   so the place is first set where the first SITE_ANCHOR_BASES bases of
   the probe align best (edit distance) within SITE_ANCHOR_SPAN bases of
   it, and the genome is compared there and up to SITE_END_SHIFT bases
   either way; and in every reference of the segment, at the place of
   the probe in it (end_origin_place_in()). A reference whose bases
   there differ from those first bases of the probe by more than
   SITE_ANCHOR_MAX_DIFFERENCES differs from the sample beside the site,
   and does not tell: the place stands. If every reference tells and
   none can be primed there, the read carries a primer (it is closer to
   the primer than to the genome) but no place of the references can be
   its site: the end is not located, and its whole primer is removed.
*/

#ifndef END_THREE_PRIME_H
#define END_THREE_PRIME_H

#include <stdbool.h>
#include <stddef.h>
#include "amplicon.h"
#include "primers.h"
#include "reference.h"

#define FLANK_MIN 4
#define FLANK_MAX 12
#define FLANK_DIFFERENCE_COST 3
#define FLANK_MARGIN 2
#define PLACE_LIKE_BASES 8
#define PLACE_LIKE_SHIFT 3
#define PLACE_LIKE_MIN 4
#define FURTHER_WINDOW 16
#define FURTHER_SLACK 20
#define FURTHER_MAX_EDITS 2
#define READ_GENOME_MIN_BASES 6
#define READ_GENOME_EXTRA 4
#define READ_GENOME_SHIFT 2
#define READ_GENOME_MARGIN 1
#define READ_GENOME_WINDOW 48
#define WHOLE_MAX_EDITS 2
#define WHOLE_BESIDE_EXTRA 2
#define WHOLE_INTO_PROBE 3
#define SITE_END_BASES 4
#define SITE_END_MIN_SAME 3
#define SITE_END_SHIFT 2
#define SITE_ANCHOR_BASES 8
#define SITE_ANCHOR_SPAN 3
#define SITE_ANCHOR_MAX_DIFFERENCES 1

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

/*
   Whether the read bases of the match <hit> of <primer> at a 3' end
   placed at <ref> are closer to the genome there than to the primer
   (see above); <outside> (<n> bases) as for end_origin_not_primer(); if
   so, the match is not a primer
*/
bool end_three_prime_reads_genome(const amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit,
    const reference_hit_t *ref, const char *outside, size_t n);

/*
   Whether the genome at the place <ref> of a 3' end, in a reference of
   its segment, can be primed by <primer> (see above): <probe> (<len>
   bases) locates the place in the other references
*/
bool end_three_prime_site_primes(const amplicon_analyzer_t *self,
    const primer_t *primer, const reference_hit_t *ref, const char *probe,
    size_t len);

/*
   Whether the read does not show <primer> at the place <ref> of a 3' end
   whose match is <hit> (see above): <outside> (<n> bases) as for
   end_origin_not_primer(), <probe> (<len> bases) the probe of the end,
   which also locates the place in the other references
*/
bool end_three_prime_place_unknown(const amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit,
    const reference_hit_t *ref, const char *outside, size_t n,
    const char *probe, size_t len);

/*
   The 3' ends of <a> (its right end, and a primer facing it) marked by
   end_three_prime_place_unknown() made not located; run once the read
   is placed. The primer stays, and the position of the right end stays
   in <inner>
*/
void end_three_prime_apply_place_unknown(amplicon_t *a);

#endif
