/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "amplicon-locate.h"
#include "junction.h"
#include "placement.h"
#include "reference.h"
#include "reference-segment.h"
#include "sequtil.h"

/* place on the references the kept part of a read of which no end was
   located (see "Placement" in amplicon.h) */
void amplicon_place(amplicon_analyzer_t *self, const char *seq,
    amplicon_t *a) {
  a->placement.found = false;
  if (self->refs == NULL || (a->left.found && a->left.ref.mapped) ||
      (a->right.found && a->right.ref.mapped))
    return;
  size_t kept = amplicon_kept_length(a);
  if (kept > 0)
    placement_locate(self->refs, seq + a->keep_from, kept, &a->placement);
}

void amplicon_template_span(const amplicon_t *a, size_t len, long *from,
    long *to) {
  if (amplicon_kept_length(a) == 0) {
    *from = 0;
    *to = -1;
    return;
  }
  bool minus = a->strand == STRAND_MINUS;
  *from = a->left.found ? a->left.hit.end + 1 :
          (minus ? (long)len - 1 - a->keep_to : a->keep_from);
  *to = a->right.found ? a->right.hit.start - 1 :
        (minus ? (long)len - 1 - a->keep_from : a->keep_to);
}

/* the right end of <a>, if located on another reference of the segment
   of the left end, given on the reference of the left end, at the same
   distance from the template bound (see reference-segment.h): a sample
   can be as close to several references of a segment, and each end of
   a read is then located on the one it matches best */
static void ends_on_one_reference(const reference_set_t *refs,
    amplicon_t *a) {
  const reference_hit_t *l = amplicon_end_position(&a->left);
  reference_hit_t *r = a->right.found && a->right.ref.mapped ?
                       &a->right.ref : &a->right.inner;
  if (l == NULL || !r->mapped || r->ref_index == l->ref_index ||
      !reference_set_one_segment(refs, l->ref_index, r->ref_index))
    return;
  r->ref_start = reference_set_position_in(refs, r, l->ref_index);
  r->ref_index = l->ref_index;
  r->ref_len = l->ref_len;
}

/* locate the junction of a read whose two ends mapped to the same
   segment, farther apart than the template between them is long (see
   "Internal deletions" in amplicon.h) */
void amplicon_find_junction(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a) {
  a->junction.found = false;
  a->n_flank_cuts = 0;
  if (self->refs == NULL)
    return;
  ends_on_one_reference(self->refs, a);
  const reference_hit_t *l = amplicon_end_position(&a->left),
                        *r = amplicon_end_position(&a->right);
  if (l == NULL || r == NULL || l->ref_index != r->ref_index ||
      l->reverse == r->reverse)
    return;
  /* the template, in the analyzed orientation and in the read */
  long from, to;
  amplicon_template_span(a, len, &from, &to);
  if (to < from)
    return;
  size_t n = (size_t)(to - from + 1);
  bool minus = a->strand == STRAND_MINUS;
  long template_from = minus ? (long)len - 1 - to : from;
  const char *template = seq + template_from;
  /* its first and last base on the plus strand of the reference */
  long first = l->reverse ? r->ref_start : l->ref_start;
  long last = l->reverse ? l->ref_start : r->ref_start;
  if (!junction_expected((long)n, last - first + 1))
    return;
  bool reversed = minus != l->reverse;
  if (reversed) {
    /* the read is the minus strand of the reference */
    XCHECKSPACEINC(self->template, &self->template_cap, n + 1, 1024);
    reverse_complement(template, n, self->template);
    self->template[n] = '\0';
    template = self->template;
  }
  junction_locate(self->refs, template, n, l->ref_index, first, last,
                  &a->junction);
  /* (in a read of the minus strand of the reference, the right flank
     comes first) */
  if (!a->junction.found)
    return;
  a->junction_at = template_from + (reversed ?
      (long)n - a->junction.offset : a->junction.offset);
  /* the cut points at the short deletions next to the junction, in the
     read: in a read of the minus strand of the reference, in the reverse
     order */
  long cuts[FLANK_DELETIONS_MAX_CUTS];
  size_t k = flank_deletions_find(self->refs, template, n, l->ref_index,
                                  &a->junction, cuts);
  for (size_t i = 0; i < k; i++)
    a->flank_cuts[i] = template_from + (reversed ?
        (long)n - cuts[k - 1 - i] : cuts[i]);
  a->n_flank_cuts = k;
}
