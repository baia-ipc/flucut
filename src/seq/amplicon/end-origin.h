/* (c) 2026 Giorgio Gonnella */

/*
   The origin of an end of a read from where its probe lies: a step of
   the classification of the ends (amplicon-cut.h).

   Terminal or internal
   --------------------

   The probe of an end, the template next to its primer, is terminal if
   it begins within the terminal window (amplicon_analyzer_use_references())
   of the terminus of its reference: the distance is counted from the
   first (or last) base of the template of each reference, after its
   conserved terminus (reference_set_terminus_distance()), less the bases
   of a segment-specific primer beyond the conserved terminus (those of
   influenza B), which the probe begins after.

   Primers which are not primers
   -----------------------------

   A match of a primer at an end of a read is not always a primer:

   - a match of which only a few bases are inside the read, the rest
     overhanging its end, fits a broken read end by chance: fewer than
     AMPLICON_MIN_INSIDE bases are kept as a primer only at an end whose
     probe is terminal, where those bases are the terminus of the segment
     whatever they are; at an internal end, fewer than
     INTERNAL_MIN_INSIDE (those of the conserved terminus, as the outer
     ones overhang) are most often a read which ends a few bases into a
     primer-like site of the genome, and are not a primer either;
   - at an internal location, a match with more errors in its conserved
     terminus than the terminus alone is allowed as a primer is a
     primer-like stretch of the genome, however few errors the tail of a
     tailed primer leaves for the whole match;
   - the genome has primer-like sites, and a read which runs on past
     one, without a primer at its end, has the site in the window of its
     end: the bases of the match and those after it then continue the
     reference where the probe lies, beyond the template, while those
     after a real primer are its tail, an adapter or the end of the
     read. A match at an internal 3' end is taken as genome if the
     first GENOME_MIN_OUTSIDE or more of the bases after it (of up to
     GENOME_COMPARED) with the match differ from the reference (edit
     distance, aligned from the probe on) by at most
     GENOME_MAX_DIFFERENCE of those bases plus the differences of the
     match alone, or its errors as a primer if fewer: the share allows
     for a sample which differs from the reference and for the errors of
     the read; a primer-like site agrees with the reference however much
     it differs from the primer, and its errors as a primer are no
     allowance for the bases after it. At an internal 5' end, all the
     bases after the match (at least GENOME_MIN_OUTSIDE, up to
     GENOME_COMPARED) with the match differ from the reference by at
     most its errors as a primer plus GENOME_MAX_DIFFERENCE of those
     bases. The genome is that of the reference of
     the probe and, for an end located by its own probe, of each other
     reference of the segment (reference-segment.h) at the place where
     the probe is found there (within GENOME_RECORD_SLACK bases, with at
     most GENOME_RECORD_MAX_ERROR_RATE errors): a sample can be much
     closer to another reference at the site than to the one its probe
     matched best. A read which ends at a primer-like site, with fewer
     bases after the match, is primed there, however much the genome is
     like the primer.

   Such a match is dropped: the end has no primer.

   A junction next to the primer
   -----------------------------

   A read with an internal deletion can keep only a few bases of the
   segment next to its primer, the rest of the probe lying beyond the
   junction: the probe is then located at the far flank, inside the
   segment, though the end was primed at the terminus. The flank at the
   terminus is the longest start of the probe which agrees with the
   template at the terminus of the same reference (at most
   JUNCTION_FLANK_MAX_DIFFERENCES differences). If it has at least
   JUNCTION_FLANK_BASES bases, the rest of the probe (at least
   JUNCTION_REST_MIN_BASES; as many as the probe has, from the template
   read inwards over JUNCTION_PROBE_FACTOR times the probe length) is
   located near the place found (within the
   flank plus JUNCTION_REST_SLACK bases, with at most
   JUNCTION_REST_MAX_ERROR_RATE errors: the far flank, with the errors
   of the read alone), and the flank differs from the reference before
   it (with the least differences within JUNCTION_SITE_SHIFT bases) by
   more than from the terminus, by at least a third of its bases and at
   least JUNCTION_SITE_MIN_DIFFERENCES differences, and the read does not
   run on collinear with the reference from the rest into the flank, the
   end is terminal: its position is moved to the terminus, so that the read,
   whose two ends are then farther apart than it is long, is searched for
   its junction and cut there as any read with an internal deletion (see
   junction.h). Some sites of internal priming are followed by bases like
   those of the template at the terminus, in a sample which differs from
   the references there: the rest of its probe then differs from the
   reference too, and the end stays internal.

   The read runs on collinear with the reference if the best extension of
   the rest into the flank, base by base without gaps (a base which
   agrees scores JUNCTION_EXTEND_MATCH, one which differs
   JUNCTION_EXTEND_MISMATCH; shifted by up to JUNCTION_SITE_SHIFT bases
   for an indel of the read, at the cost of JUNCTION_EXTEND_GAP_OPEN plus
   JUNCTION_EXTEND_GAP_EXTEND for each base of shift), covers at least
   JUNCTION_COLLINEAR_BASES bases and leaves fewer than
   JUNCTION_FLANK_BASES of the flank. At a site of internal priming
   which looks like the terminus, the read is the site up to the primer,
   and only its last bases differ from the reference; at a junction the
   reference before the rest is unrelated to the flank, and an extension
   of three or more bases is rare. Flanks shorter than JUNCTION_FLANK_BASES
   are not taken, even when they agree with the terminus base by base:
   at sites of internal priming they make more ends terminal by mistake
   than they find junctions.
*/

#define JUNCTION_FLANK_BASES 8
#define JUNCTION_COLLINEAR_BASES 3
#define JUNCTION_FLANK_MAX_DIFFERENCES 1
#define JUNCTION_SITE_MIN_DIFFERENCES 3
#define JUNCTION_SITE_SHIFT 3
#define JUNCTION_SITE_DIVISOR 3
#define JUNCTION_REST_MIN_BASES 12
#define JUNCTION_REST_SLACK 4
#define JUNCTION_REST_MAX_ERROR_RATE 0.15
#define JUNCTION_PROBE_FACTOR 2
#define JUNCTION_EXTEND_MATCH 2
#define JUNCTION_EXTEND_MISMATCH (-4)
#define JUNCTION_EXTEND_GAP_OPEN 4
#define JUNCTION_EXTEND_GAP_EXTEND 2

#ifndef END_ORIGIN_H
#define END_ORIGIN_H

#include <stdbool.h>
#include <stddef.h>
#include "amplicon.h"
#include "primers.h"
#include "reference.h"

/* the bases outside a primer compared with the reference, at most */
#define END_ORIGIN_MAX_OUTSIDE 20

/* The origin of an end whose primer is <primer> and whose probe is at
   <hit> (mapped) */
end_origin_t end_origin_of(const amplicon_analyzer_t *self,
    const primer_t *primer, const reference_hit_t *hit);

/* Whether the probe <probe> (length <len>) of an end, located inside a
   segment at <hit>, begins with the template at the terminus of the same
   reference (see above); if so, <hit> is moved there */
bool end_origin_flank_at_terminus(const amplicon_analyzer_t *self,
    const char *probe, size_t len, reference_hit_t *hit);

/*
   The bases outside the match <hit> of a primer at the left end (or, if
   <right>, at the right end) of the analyzed orientation of the read
   <seq> (length <len>; <minus>: the read is the reverse complement of
   the analyzed orientation): from the end of the read, at most
   END_ORIGIN_MAX_OUTSIDE bases outside the match, to its inner base,
   read towards the probe; their number into <n>. The result is <seq>
   itself or a buffer of the analyzer.
*/
const char* end_origin_outside(amplicon_analyzer_t *self, const char *seq,
    size_t len, const primer_hit_t *hit, bool right, bool minus,
    size_t *n);

/*
   Whether the match <hit> of the primer <primer> at an end, whose probe
   is at <ref> (mapped), is not a primer (see above): <outside> are the
   bases from the outer end of the read (at most END_ORIGIN_MAX_OUTSIDE
   before the match) to the last base of the match, <n> of them, read
   towards the probe (for the right end, the reverse complement of the
   read); <probe> (<len> bases), if not NULL, is searched in the other
   references of the segment of <ref>, and the genome compared there too;
   <three_prime>: the end is a 3' end (of a primer of the right end, or
   of one of the left end facing the layout)
*/
bool end_origin_not_primer(amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit, end_origin_t origin,
    const char *outside, size_t n, const reference_hit_t *ref,
    const char *probe, size_t len, bool three_prime);

/*
   The place of the mapped probe <ref> in the reference <r>, another
   reference of the same segment and subtype (see reference-segment.h):
   the probe <probe> (<len> bases) searched within GENOME_RECORD_SLACK
   bases of the same distance from the terminus, with at most
   GENOME_RECORD_MAX_ERROR_RATE errors, into <other>; false if <r> is
   <ref>'s own reference, of another segment, or the probe is not found
*/
bool end_origin_place_in(const amplicon_analyzer_t *self,
    const reference_hit_t *ref, size_t r, const char *probe, size_t len,
    reference_hit_t *other);

/*
   The origin of each end of <a> (found in the read <seq>, length <len>)
   whose primer was found but whose own probe was not located, from the
   position of the end found from inside the read (amplicon-inner.h),
   if the bases between the end and the probe which located it agree
   with the reference: a primer of an end whose first bases differ from
   the references (a variable site of the sample) is located by the
   template further inside. The conserved terminus of such an end is not
   kept (its whole primer is removed, as at an end whose origin is
   unknown).
*/
void end_origin_from_inside(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a);

#endif
