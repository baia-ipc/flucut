/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <limits.h>
#include <string.h>
#include "read-cover.h"
#include "reference.h"
#include "segments.h"

/* the segment (1 to 8, 0: unknown) of the reference <i> */
static int ref_segment(const fasta_t *refs, size_t i) {
  const char *description = refs->records[i].description;
  return description == NULL ? 0 : segments_of_description(description);
}

/* the distance of the length of the reference <i> from <span> */
static long length_distance(const fasta_t *refs, size_t i, long span) {
  long d = (long)refs->records[i].seq_len - span;
  return d < 0 ? -d : d;
}

/* whether the length <span> of a complete amplicon is that of one
   segment, among the references considered by <set> (NULL: all): false
   if no reference is within LENGTH_TOLERANCE, or if a reference of
   another segment is too close in length to tell the two apart (e.g.
   PB2 and PB1; the references of a segment, e.g. of several subtypes,
   have similar lengths). A reference of unknown segment is taken as a
   segment of its own */
#define LENGTH_TOLERANCE 80
static bool length_of_one_segment(const fasta_t *refs,
    const reference_set_t *set, long span) {
  long best = -1, best_d = LONG_MAX;
  for (size_t i = 0; i < refs->n_records; i++) {
    if (set != NULL && !reference_set_allows(set, i))
      continue;
    long d = length_distance(refs, i, span);
    if (d < best_d) {
      best_d = d;
      best = (long)i;
    }
  }
  if (best < 0 || best_d > LENGTH_TOLERANCE)
    return false;
  int segment = ref_segment(refs, (size_t)best);
  for (size_t i = 0; i < refs->n_records; i++) {
    if (i == (size_t)best || (set != NULL && !reference_set_allows(set, i)))
      continue;
    if (segment != 0 && ref_segment(refs, i) == segment)
      continue;
    if (length_distance(refs, i, span) - best_d < LENGTH_TOLERANCE)
      return false;   /* ambiguous */
  }
  return true;
}

/* the distance of the 5' end of the amplicon of a placed read from the
   terminus of the reference at which it would start; <minus>: the read
   is the minus strand of its amplicon (the amplicon then runs along the
   reference in the direction opposite to that of the read) */
static long placed_start_distance(const placement_t *p, bool minus) {
  return p->reverse != minus ? p->ref_len - p->to : p->from;
}

/* the class of a read with a 5' primer: terminal or internal, on its
   strand */
static size_t primed_cover(bool internal, bool minus) {
  if (internal)
    return minus ? COVER_INTERNAL_5P_MINUS : COVER_INTERNAL_5P_PLUS;
  return minus ? COVER_TERMINAL_MINUS : COVER_TERMINAL_PLUS;
}

/* the window within which the 5' end of a read of <span> bases, inferred
   from another position, is at the terminus of its segment: it grows
   with the span to allow for the indels of a long read */
static long start_window(long span) {
  return 60 + span / 20;
}

/* the span and the class of a read by the position <lp> of its left
   (5') end, and that of its right end <rp> if on the same reference
   (<both>). A position reported for an end read towards the start of the
   reference (a reverse hit, see reference_hit_t) is that of the last
   base of the span */
static void locate_by_left(const amplicon_t *a, const reference_hit_t *lp,
    const reference_hit_t *rp, bool both, long span, read_cover_t *c) {
  const amplicon_end_t *l = &a->left;
  bool minus = a->strand == STRAND_MINUS;
  c->ref = lp->ref_index;
  c->from = lp->ref_start;
  if (both) {
    /* the two ends: first and last base, in either order */
    c->to = rp->ref_start;
    if (c->from > c->to) {
      long t = c->from; c->from = c->to; c->to = t;
    }
    c->to++;
  } else if (lp->reverse) {
    /* the amplicon is on the minus strand of the reference: it runs
       from its 5' end towards the start of the reference */
    c->to = c->from + 1;
    c->from = c->to - span;
  } else {
    c->to = c->from + span;
  }
  /* the origin of the 5' end: that of its primer (end-origin.h); without
     a primer the read is a fragment of unknown origin (grey); with a
     primer of unknown origin, from where the end found from inside the
     read falls (the window allows for its approximation) */
  if (!l->found)
    c->cover = COVER_NO_PRIMER;
  else
    c->cover = primed_cover(l->origin != ORIGIN_UNKNOWN ?
        l->origin == ORIGIN_INTERNAL :
        !reference_hit_is_terminal(lp, start_window(span)), minus);
}

/* the span and the class of a read of which only the 3' end is located,
   at <rp> (the 5' end was not found from inside the read either): the
   read is placed by it and its length, towards the start of the
   reference from the 3' end or, for an amplicon on the minus strand of
   the reference (the probe of its 3' end maps forward), towards the end
   of the reference. With no 5' primer it is a fragment of unknown origin
   (grey); with a 5' primer whose probe did not map (a noisy read start),
   the 5' origin is inferred from where the 5' end falls: within a window
   of the segment terminus is a 5' terminal read, deeper is internal
   priming */
static void locate_by_right(const amplicon_t *a, const reference_hit_t *rp,
    long span, read_cover_t *c) {
  c->ref = rp->ref_index;
  if (rp->reverse) {
    c->to = rp->ref_start + 1;
    c->from = c->to - span;
  } else {
    c->from = rp->ref_start;
    c->to = c->from + span;
  }
  if (!a->left.found) {
    c->cover = COVER_NO_PRIMER;
    return;
  }
  long start = rp->reverse ? c->from : rp->ref_len - c->to;
  c->cover = primed_cover(start > start_window(span),
                          a->strand == STRAND_MINUS);
}

/* the span and the class of a read of which no end mapped, placed by a
   probe from inside it (see placement.h); its 5' origin as above */
static void locate_by_placement(const amplicon_t *a, long span,
    read_cover_t *c) {
  const placement_t *p = &a->placement;
  bool minus = a->strand == STRAND_MINUS;
  c->ref = p->ref_index;
  c->from = p->from;
  c->to = p->to;
  c->cover = !a->left.found ? COVER_NO_PRIMER :
      primed_cover(placed_start_distance(p, minus) > start_window(span),
                   minus);
}

/* the probe of the 3' (right) end of <a> if that end was internally
   primed, else NULL: a primer found there, its probe mapped, and not at
   a terminus (the origin of the end, see amplicon.h). The primer is that
   of the right end or, where there is none, a primer of the left end
   facing the layout (amplicon_t.facing); that one decides the class of
   a read placed by its other ends, but does not place it, so that where
   a read lies does not depend on it. Where the read ends is not
   evidence: without its own primer, the end is that of a broken
   molecule; with a primer whose probe was not located, the end has the
   origin found from inside the read, if any (end-origin.h) */
static const reference_hit_t* right_end_internal(const amplicon_t *a) {
  if (a->right.found)
    return a->right.origin == ORIGIN_INTERNAL ?
           amplicon_end_position(&a->right) : NULL;
  return a->facing.found && a->facing.ref.mapped &&
         a->facing.origin == ORIGIN_INTERNAL ? &a->facing.ref : NULL;
}

/* whether the 5' end of <a> reads the wrong way for its role: its probe
   maps towards the start of the reference on an amplicon of the plus
   strand, or forward on one of the minus strand (<lp>: its position). A
   Uni12-side primer found at the start of a read, with the bases of the
   3' terminus of the segment read backwards beside it, is not a 5' end:
   the read is of the minus strand, and starts at its 3' end */
static bool left_reads_backwards(const amplicon_t *a,
    const reference_hit_t *lp) {
  return a->left.found && lp != NULL &&
         lp->reverse != (a->strand == STRAND_MINUS);
}

/* the class of a read internally primed at its 3' end, if that end
   decides it: the 5' end decides first if it was internally primed
   too, and a read with an internal deletion is one whatever its ends
   (set_deletion() after this) */
static void apply_right_end(const amplicon_t *a, read_cover_t *c) {
  if (right_end_internal(a) == NULL)
    return;
  if (c->cover == COVER_TERMINAL_PLUS || c->cover == COVER_TERMINAL_MINUS ||
      c->cover == COVER_NO_PRIMER)
    c->cover = a->strand == STRAND_MINUS ? COVER_INTERNAL_3P_MINUS :
               COVER_INTERNAL_3P_PLUS;
}

/* a read with both ends mapped much farther apart than its template:
   its two flanks, up to its junction if located, or else half of the
   template on each side */
static void set_deletion(const amplicon_t *a, long span, read_cover_t *c) {
  c->cover = COVER_DELETION;
  if (a->junction.found) {
    c->left_to = a->junction.left_to;
    c->right_from = a->junction.right_from;
  } else {
    c->left_to = c->from + span / 2;
    c->right_from = c->to - (span - span / 2);
  }
}

/* the bases of the conserved terminus kept at the end <e> if <hit> is the
   position of its probe (not one found from inside the read) */
static long terminus_kept_at(const amplicon_end_t *e,
    const reference_hit_t *hit) {
  return hit == &e->ref ? e->terminus_kept : 0;
}

/* move the depth span of <c> out by the <k> kept terminus bases of an end
   whose probe reads forward (<reverse> false: the end is at the start of
   the span) or backward (at its stop); <both>: both ends are placed, so
   only the side of this end moves; else the end places the whole span,
   whose length includes the terminus, and the span moves as a whole */
static void move_out(read_cover_t *c, long k, bool reverse, bool both) {
  long d = reverse ? k : -k;
  if (!both) {
    c->depth_from += d;
    c->depth_to += d;
  } else if (reverse) {
    c->depth_to += d;
  } else {
    c->depth_from += d;
  }
}

/* the bases of the read on the reference: the span <c>, with the kept
   conserved terminus bases of the end or ends placed by their probe */
static void set_depth_span(const amplicon_t *a, const reference_hit_t *lp,
    const reference_hit_t *rp, bool both, read_cover_t *c) {
  c->depth_from = c->from;
  c->depth_to = c->to;
  if (lp != NULL) {
    move_out(c, terminus_kept_at(&a->left, lp), lp->reverse, both);
    if (both)
      move_out(c, terminus_kept_at(&a->right, rp), rp->reverse, both);
  } else if (rp != NULL) {
    move_out(c, terminus_kept_at(&a->right, rp), rp->reverse, both);
  }
}

bool read_cover_locate(const fasta_t *refs, const reference_set_t *set,
    const amplicon_t *a, read_cover_t *cover) {
  assert(a != NULL);
  assert(cover != NULL);
  memset(cover, 0, sizeof(read_cover_t));
  if (refs == NULL)
    return false;
  const amplicon_end_t *l = &a->left, *r = &a->right;
  /* the positions of the ends: those of their probes, or else those
     found from inside the read (see amplicon.h) */
  const reference_hit_t *lp = amplicon_end_position(l),
                        *rp = amplicon_end_position(r);
  long span = (long)amplicon_kept_length(a);
  bool both = false;
  if (lp != NULL) {
    both = rp != NULL && rp->ref_index == lp->ref_index;
    locate_by_left(a, lp, rp, both, span, cover);
  } else if (rp != NULL) {
    locate_by_right(a, rp, span, cover);
  } else if (a->placement.found) {
    locate_by_placement(a, span, cover);
  } else {
    /* nothing in the references places the read. A complete amplicon
       (both primers found, e.g. with a noisy read start) whose length
       is that of one segment is noted as such: the length alone does
       not say which segment it is, so the read is counted apart and
       covers nothing */
    cover->by_length = l->found && r->found && span > 0 &&
                       length_of_one_segment(refs, set, span);
    return false;
  }
  /* with a Uni12-side primer facing the layout instead of a right
     primer, and a 5' end which reads backwards, the facing primer is the
     5' end of a read of the other strand: if it is internal, so is the
     5' end of the read */
  if (!r->found && right_end_internal(a) != NULL &&
      left_reads_backwards(a, lp))
    cover->cover = primed_cover(true, a->strand == STRAND_PLUS);
  apply_right_end(a, cover);
  if (both && (a->junction.found ||
               junction_certain(span, cover->to - cover->from)))
    set_deletion(a, span, cover);
  set_depth_span(a, lp, rp, both, cover);
  cover->located = true;
  return true;
}

size_t read_cover_category(const read_cover_t *cover) {
  assert(cover != NULL);
  if (!cover->located)
    return cover->by_length ? READ_CATEGORY_UNPLACED_AMPLICON :
                              READ_CATEGORY_UNPLACED_FRAGMENT;
  switch (cover->cover) {
    case COVER_TERMINAL_PLUS:
    case COVER_TERMINAL_MINUS:
      return READ_CATEGORY_TERMINAL_5P;
    case COVER_INTERNAL_5P_PLUS:
    case COVER_INTERNAL_5P_MINUS:
      return READ_CATEGORY_INTERNAL_5P;
    case COVER_INTERNAL_3P_PLUS:
    case COVER_INTERNAL_3P_MINUS:
      return READ_CATEGORY_INTERNAL_3P;
    case COVER_DELETION:
      return READ_CATEGORY_DELETION;
    default:  /* placed, without a 5' primer */
      return READ_CATEGORY_FRAGMENT;
  }
}

const char* read_category_name(size_t category) {
  static const char *const names[READ_N_CATEGORIES] = {
      "terminal_5p", "internal_5p", "internal_3p", "deletion", "fragment",
      "unplaced_amplicon", "unplaced_fragment"};
  assert(category < READ_N_CATEGORIES);
  return names[category];
}
