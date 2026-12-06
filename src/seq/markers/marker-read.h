/* (c) 2026 Giorgio Gonnella */

/*
   Reading the markers (markers.h) out of one read.

   Which reads are read is left to the caller: a read located on a
   reference, of either platform, is read for the markers of the
   segment of that reference only, with the anchors of that reference
   and near where the read covers them; one placed on no segment is not
   read.
*/

#ifndef MARKER_READ_H
#define MARKER_READ_H

#include <stddef.h>
#include "marker-counts.h"
#include "markers.h"

/*
   Read the markers of <chosen> (MARKER_N_MARKERS anchors, NULL where
   the sample has none, see marker_anchors_chosen()) out of the <len>
   bases of <read>, with at most <max_error_rate> of its length as
   errors in an anchor, and count them in <counts>. The reference
   residues reported are those of <chosen>.

   <ref>: the reference the read was located on. Only the markers of
   its segment are looked for, with the anchors of that reference in
   <anchors> (marker_anchors_of()): the reads of a sample are placed on
   any of the references kept for its segment, and the positions of an
   anchor differ between them. A read whose reference, of the segment,
   has no anchor for a marker is read with those of <chosen>, in the
   whole read, as a read not located. Negative where the read was not
   located (flucut does not read such a read; the tests do): then
   every marker of <chosen> is, with its anchors.

   <breaks>: where the read does not follow its reference. A marker is
   read only from a stretch which has none of them, because the bases
   there are not the ones the position is named after:

   - a cut is a position at which the read is not contiguous - the
     junction of an internal deletion and the short deletions beside it
     (amplicon.h). A read with one is two flanks of the segment joined,
     and the bases before the junction come from somewhere else;
   - a blocked stretch is one whose bases are not the template: a
     primer which matched inside the read (amplicon.h). A read joined
     at a segment terminus carries the primer there, and a window read
     across it reads the primer: the terminus AGCAAAAGCAGG gives K at a
     marker which reads one codon, and SKS at one which reads three.

   The breaks are those of the read as it arrived, whether or not the
   output is written in pieces (--deletions): what a marker says is
   about the sample, not about how the reads are written.
*/
/* a stretch, 0-based with the last position included */
typedef struct {
  long from, to;
} marker_span_t;

/* how far the stretch of the reference a read covers may be wrong
   before a marker is refused for lying outside it: the span is
   estimated from where the ends of the read mapped and from its length,
   not from an alignment (read-cover.h) */
#define MARKER_PLACEMENT_SLACK 100

/*
   The second anchor of a span marker, in a read which carries the first
   one but not the second within the errors allowed, is looked for once
   more where the reference puts it: between these shares of the
   distance between the two anchors in the reference, counted from the
   match of the first anchor, and with these errors as a share of its
   length. A sample whose own peptide differs from that of every
   reference by more than the usual errors is read that way; the
   position is what keeps a match of so many errors from being a chance
   one, so the wider search is made nowhere else in the read.

   The window accepts a stretch a quarter shorter or a quarter longer
   than the one of the reference, which covers the deletions a stalk
   carries (60 bases of 429 in the neuraminidase of poultry-adapted
   viruses) together with the indels of a long read.
*/
#define MARKER_SPAN_NEAREST 0.75
#define MARKER_SPAN_FARTHEST 1.25
#define MARKER_SPAN_ERROR_RATE 0.33

typedef struct {
  const long *cuts;                /* in the read */
  size_t n_cuts;
  const marker_span_t *blocked;    /* in the read */
  size_t n_blocked;
  /* the stretches of the reference the read covers (one, or two for a
     read with an internal deletion), in the reference. The anchor must
     lie in one of them: a read whose anchor matched where the read does
     not reach is joined there, and the bases beside the match are of
     another part of the segment. None: the read was not located, and
     the anchor itself says where it is */
  const marker_span_t *covered;
  size_t n_covered;
  /* the position in the read of the first base of the covered
     stretches (the first base flucut keeps of it): with them, it says
     about where the read carries an anchor, which is then looked for
     near there first (marker-read.c) */
  long read_from;
} marker_breaks_t;

void marker_read_sites(const marker_anchors_t *anchors,
    const marker_reference_t *const *chosen, long ref,
    const marker_breaks_t *breaks, const char *read, size_t len,
    double max_error_rate, marker_counts_t *counts);

#endif
