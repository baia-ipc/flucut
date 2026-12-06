/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "amplicon-inner.h"
#include "amplicon-locate.h"
#include "junction.h"
#include "reference.h"
#include "reference-anchor.h"
#include "reference-segment.h"
#include "sequtil.h"
/* the greatest share of the bases between an end and the probe which
   located it from inside which may differ from the reference, for the
   bases to be taken as continuing the reference there, and the same at
   a terminus (where a sample can differ more from a reference) */
#define INNER_MAX_DIFFERENCE 0.3
#define INNER_MAX_TERMINAL_DIFFERENCE 0.4

/* the same at a terminus for the bases to fit it, so that the origin of
   the end is taken from there (end-origin.h): a share near that of
   unrelated sequences would make terminal ends of any read whose first
   bases differ from the reference */
#define INNER_MAX_FITTING_DIFFERENCE 0.2

/* the search of the probe of an end where the other end puts it (see
   locate_near_other()): the errors allowed, and the slack around the
   position expected */
#ifndef INNER_NEAR_MAX_ERROR_RATE
#define INNER_NEAR_MAX_ERROR_RATE 0.35
#endif
#define INNER_NEAR_SLACK 20
#define INNER_NEAR_SLACK_SHARE 0.05

/* where the template of a complete amplicon begins or ends in a
   reference: after its conserved terminus (at most this many bases),
   or, in a reference without its terminus, at its first or last base;
   a reference can lack some more bases, or have a few more: the end of
   a read is searched up to INNER_TERMINUS_SLACK bases from both */
#define INNER_TERMINUS_LEN 13
#define INNER_TERMINUS_SLACK 8

/*
   The position of an end with a primer, located by a probe <shift> bases
   inside the template, at <hit>: the <shift> bases <skipped> between the
   end and the probe (read from the end inwards) are compared with the
   reference. If they continue it up to the probe, the end is <shift>
   bases before the probe. If they do not, the template has a junction
   among them: the probe is of the other flank of an internal deletion,
   and the end is where the primer of a complete amplicon is, at the
   terminus of the segment, if the bases agree with the reference there;
   otherwise the end is taken as if the bases continued the reference,
   and <fits> is set to false (it is true if the bases continue the
   reference up to the probe, or agree with it at the terminus within
   INNER_MAX_FITTING_DIFFERENCE).
*/
static long inner_end_position(amplicon_analyzer_t *self,
    const char *skipped, long shift, const reference_hit_t *hit,
    bool *fits) {
  long continued = hit->ref_start + (hit->reverse ? shift : -shift);
  *fits = true;
  if (shift == 0)
    return continued;
  /* the skipped bases on the plus strand of the reference: before the
     probe, or, for a probe of the minus strand, after it */
  const char *plus = skipped;
  if (hit->reverse) {
    XCHECKSPACEINC(self->template, &self->template_cap, (size_t)shift + 1,
                   1024);
    reverse_complement(skipped, (size_t)shift, self->template);
    self->template[shift] = '\0';
    plus = self->template;
  }
  long differences = junction_flank_differences(self->refs, plus,
      (size_t)shift, hit->ref_index,
      hit->reverse ? hit->ref_start + 1 : hit->ref_start - 1,
      !hit->reverse);
  if ((double)differences <= INNER_MAX_DIFFERENCE * (double)shift)
    return continued;
  long best = -1, best_end = continued;
  for (long d = -INNER_TERMINUS_SLACK;
       d <= INNER_TERMINUS_LEN + INNER_TERMINUS_SLACK; d++) {
    /* (d: bases of the reference before the end, at that terminus) */
    long end = hit->reverse ? hit->ref_len - 1 - d : d;
    differences = junction_flank_differences(self->refs, plus,
        (size_t)shift, hit->ref_index, end, hit->reverse);
    if (best < 0 || differences < best) {
      best = differences;
      best_end = end;
    }
  }
  *fits = (double)best <= INNER_MAX_FITTING_DIFFERENCE * (double)shift;
  return (double)best <= INNER_MAX_TERMINAL_DIFFERENCE * (double)shift ?
         best_end : continued;
}

/* where the probe of an end at the start (<at_start>) or at the end of a
   template of <n> bases begins, if the other end is at <other>: on the
   other strand of its reference, <n> - 1 bases away */
static long expected_start(long n, const reference_hit_t *other) {
  return other->reverse ? other->ref_start - (n - 1) :
                          other->ref_start + (n - 1);
}

/* the probe <probe> (<len> bases) of the end of a template of <n> bases
   whose other end is at <other>, searched where that end and the length
   put it (see locate_near_other()), in the reference of <other> and in
   the other references of its segment and subtype which have both their
   termini, as <other>'s, also those which the sample was
   not restricted to (a sample can be closer to another one at this end,
   and the place, fixed by the other end, leaves no room for a chance
   match elsewhere); the best match into <out>, moved to the reference
   of <other> */
static void locate_near_in_segment(amplicon_analyzer_t *self,
    const char *probe, long len, long n, const reference_hit_t *other,
    long slack, reference_hit_t *out) {
  out->mapped = false;
  for (size_t r = 0; r < reference_set_size(self->refs); r++) {
    if (!reference_set_same_segment(self->refs, other->ref_index, r))
      continue;
    reference_hit_t moved = *other, hit;
    moved.ref_index = r;
    moved.ref_start = reference_set_position_in(self->refs, other, r);
    reference_set_locate_near(self->refs, probe, (size_t)len, r,
                              !other->reverse, expected_start(n, &moved),
                              slack, INNER_NEAR_MAX_ERROR_RATE, &hit);
    if (hit.mapped && (!out->mapped || hit.n_errors < out->n_errors ||
                       (hit.n_errors == out->n_errors &&
                        r == other->ref_index)))
      *out = hit;
    /* at the terminus, if a better match: a read with an internal
       deletion has its end there, not where its length puts it */
    long first, last;
    reference_set_template_bounds(self->refs, r, &first, &last);
    reference_set_locate_near(self->refs, probe, (size_t)len, r,
                              !other->reverse,
                              other->reverse ? first : last,
                              INNER_TERMINUS_SLACK,
                              INNER_NEAR_MAX_ERROR_RATE, &hit);
    if (hit.mapped && (!out->mapped || hit.n_errors < out->n_errors))
      *out = hit;
  }
  /* the end is given on the reference of the other end, at the same
     distance from the template bound */
  if (out->mapped && out->ref_index != other->ref_index) {
    out->ref_start = reference_set_position_in(self->refs, out,
                                               other->ref_index);
    out->ref_index = other->ref_index;
    out->ref_len = other->ref_len;
  }
}

/* the end at the start (<at_start>) or at the end of the template (<n>
   bases at <template>) not located by its probes: its own probe is
   searched where the other end, at <other>, and the length of the
   template put it, with the errors INNER_NEAR_MAX_ERROR_RATE, within
   INNER_NEAR_SLACK bases plus a share INNER_NEAR_SLACK_SHARE of the
   template (the indels of the read); into <out> and <fits> as by
   locate_from_inside(). A template at most twice as long as the probes,
   whose own probe is not found there, is placed by the other end and its
   length alone */
static void locate_near_other(amplicon_analyzer_t *self,
    const char *template, long n, bool at_start,
    const reference_hit_t *other, bool short_by_other,
    reference_hit_t *out, bool *fits) {
  long len = (long)reference_set_probe_len(self->refs);
  if (len > n)
    len = n;
  const char *probe = template;
  if (!at_start) {
    reverse_complement(template + n - len, (size_t)len, self->probe);
    self->probe[len] = '\0';
    probe = self->probe;
  }
  long slack = INNER_NEAR_SLACK + (long)(INNER_NEAR_SLACK_SHARE * (double)n);
  locate_near_in_segment(self, probe, len, n, other, slack, out);
  if (!out->mapped && short_by_other &&
      n <= 2 * (long)reference_set_probe_len(self->refs)) {
    /* a short template: the probe of the other end, which was located,
       covers most of it, and puts the end where the template ends */
    *out = *other;
    out->reverse = !other->reverse;
    out->ref_start = expected_start(n, other);
    out->n_errors = -1;
    out->ambiguous = false;
    out->mapped = true;
  }
  *fits = out->mapped;
}

/* locate from inside the template (<n> bases at <template> in the read)
   one of its ends, the one at its start (<at_start>) or the one at its
   end, by probes read from that end inwards; <other>: the position of
   the other end, if known: the probe must then map to its reference, on
   the other strand; <primer>: the end has a primer (see
   inner_end_position()). Into <out> (mapped: false if no probe is
   located), and into <fits> whether the bases between the end and the
   probe agree with the reference */
static void locate_from_inside(amplicon_analyzer_t *self,
    const char *template, long n, bool at_start, bool primer,
    const reference_hit_t *other, reference_hit_t *out, bool *fits) {
  long probe_len = (long)reference_set_probe_len(self->refs);
  out->mapped = false;
  *fits = false;
  for (long i = 0; i < AMPLICON_INNER_PROBES; i++) {
    /* (the probe must not reach the bases of the probe of the other
       end) */
    long shift = i * probe_len;
    if (shift + 2 * probe_len > n)
      break;
    const char *probe = template + shift;
    if (!at_start) {
      reverse_complement(template + n - shift - probe_len,
                         (size_t)probe_len, self->probe);
      self->probe[probe_len] = '\0';
      probe = self->probe;
    }
    /* with the other end: in its reference, on the other strand;
       without: wherever the k-mers of the probe find it */
    reference_hit_t hit;
    if (other != NULL)
      reference_set_locate_in(self->refs, probe, (size_t)probe_len,
                              other->ref_index, !other->reverse, &hit);
    else
      reference_set_locate_seeded(self->refs, probe, (size_t)probe_len,
                                  &hit);
    if (!hit.mapped)
      continue;
    /* from the first base of the probe out to the end of the template */
    if (!primer) {
      hit.ref_start += hit.reverse ? shift : -shift;
      *fits = true;
    } else {
      const char *skipped = template;
      if (!at_start && shift > 0) {
        XCHECKSPACEINC(self->skipped, &self->skipped_cap,
                       (size_t)shift + 1, 256);
        reverse_complement(template + n - shift, (size_t)shift,
                           self->skipped);
        self->skipped[shift] = '\0';
        skipped = self->skipped;
      }
      hit.ref_start = inner_end_position(self, skipped, shift, &hit, fits);
    }
    *out = hit;
    break;
  }
  if (other == NULL || (out->mapped && *fits))
    return;
  /* not found, or found with skipped bases which fit neither the
     reference nor its terminus (a sample which differs from the
     reference there): the end's own probe where the other end puts it,
     if found there */
  reference_hit_t near;
  bool near_fits;
  locate_near_other(self, template, n, at_start, other, !out->mapped,
                    &near, &near_fits);
  if (near.mapped) {
    *out = near;
    *fits = near_fits;
  }
}

/* the ends of the template (<n> bases at <template>) of a read neither of
   whose ends was located: if the template is anchored in a reference
   (reference-anchor.h), the probe of each end with a primer is searched
   where the anchor puts it, as where the other end puts it in
   locate_near_other(); <minus>: the read is of the minus strand (its
   left end is at the end of the template) */
static void locate_by_anchor(amplicon_analyzer_t *self,
    const char *template, long n, bool minus, amplicon_t *a) {
  reference_hit_t start, end;
  if (!reference_anchor_find(self->anchor, template, (size_t)n, &start,
                             &end))
    return;
  /* (locate_near_other() takes the place of the other end: the end at
     the start of the template is where <end> puts it, and so on) */
  amplicon_end_t *at_start = minus ? &a->right : &a->left,
                 *at_end = minus ? &a->left : &a->right;
  if (at_start->found)
    locate_near_other(self, template, n, true, &end, false,
                      &at_start->inner, &at_start->inner_fits);
  if (at_end->found)
    locate_near_other(self, template, n, false, &start, false,
                      &at_end->inner, &at_end->inner_fits);
}

/* the probe of the end at the start (<at_start>) or at the end of the
   template (<n> bases at <template>), read from that end inwards, in a
   buffer of its own (locate_near_other() uses self->probe); its length
   into <len> */
static const char* terminus_probe(amplicon_analyzer_t *self,
    const char *template, long n, bool at_start, long *len) {
  *len = (long)reference_set_probe_len(self->refs);
  if (*len > n)
    *len = n;
  if (at_start)
    return template;
  XCHECKSPACEINC(self->skipped, &self->skipped_cap, (size_t)*len + 1, 256);
  reverse_complement(template + n - *len, (size_t)*len, self->skipped);
  self->skipped[*len] = '\0';
  return self->skipped;
}

/* the end at the start (<at_start>) or at the end of the template (<n>
   bases at <template>), the left end of the amplicon if <left>, at the
   terminus of a reference, where the primer of a complete amplicon puts
   it, and the other end where it and the length of the template put
   it (locate_near_other()), both with the errors
   INNER_NEAR_MAX_ERROR_RATE; the pair with the fewest errors among the
   references considered into <term>, <far> and <far_fits>; the total
   of its errors returned, -1 if none */
static long locate_pair_at_terminus(amplicon_analyzer_t *self,
    const char *template, long n, bool at_start, bool left,
    reference_hit_t *term, reference_hit_t *far, bool *far_fits) {
  long len, best = -1;
  const char *probe = terminus_probe(self, template, n, at_start, &len);
  for (size_t r = 0; r < reference_set_size(self->refs); r++) {
    if (!reference_set_allows(self->refs, r))
      continue;
    long first, last;
    reference_set_template_bounds(self->refs, r, &first, &last);
    reference_hit_t hit, f;
    reference_set_locate_near(self->refs, probe, (size_t)len, r, !left,
                              left ? first : last, INNER_TERMINUS_SLACK,
                              INNER_NEAR_MAX_ERROR_RATE, &hit);
    if (!hit.mapped || (best >= 0 && hit.n_errors >= best))
      continue;
    bool fits;
    locate_near_other(self, template, n, !at_start, &hit, false, &f, &fits);
    if (!f.mapped || (best >= 0 && hit.n_errors + f.n_errors >= best))
      continue;
    best = hit.n_errors + f.n_errors;
    *term = hit;
    *far = f;
    *far_fits = fits;
  }
  return best;
}

/* the ends of the template (<n> bases at <template>, too short for an
   anchor) of a read neither of whose ends was located: one end with a
   primer at the terminus of a reference, the other where the template
   ends (see locate_pair_at_terminus()); of the two ways (the left or
   the right end at its terminus), the one with fewer errors. A short
   amplicon of a sample which differs much from every reference at the
   start of a segment (an amplicon primed inside the segment near its
   start) is thus located: two probes in agreement with the length of
   the template, near a terminus, leave little room for a chance match */
static void locate_at_terminus(amplicon_analyzer_t *self,
    const char *template, long n, bool minus, amplicon_t *a) {
  reference_hit_t lt, lf, rt, rf;
  bool lfits = false, rfits = false;
  long l = a->left.found ? locate_pair_at_terminus(self, template, n,
               !minus, true, &lt, &lf, &lfits) : -1;
  long r = a->right.found ? locate_pair_at_terminus(self, template, n,
               minus, false, &rt, &rf, &rfits) : -1;
  if (l < 0 && r < 0)
    return;
  if (l >= 0 && (r < 0 || l <= r)) {
    a->left.inner = lt;
    a->left.inner_fits = true;
    a->right.inner = lf;
    a->right.inner_fits = lfits;
  } else {
    a->right.inner = rt;
    a->right.inner_fits = true;
    a->left.inner = rf;
    a->left.inner_fits = rfits;
  }
}

/* locate from inside the read the ends which were not located (see
   "Ends located from inside" in amplicon.h): each with the position of
   the other one, if known; if neither is, the left one first, then the
   right one, then the left one again if only the right one was found */
void amplicon_locate_inner_ends(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a) {
  a->left.inner.mapped = a->right.inner.mapped = false;
  if (self->refs == NULL)
    return;
  long from, to;
  amplicon_template_span(a, len, &from, &to);
  long n = to - from + 1;
  if (n <= 0)
    return;
  bool minus = a->strand == STRAND_MINUS;
  /* the template in the read: the left end of the amplicon is its start,
     or, in a read of the minus strand, its end */
  const char *template = seq + (minus ? (long)len - 1 - to : from);
  bool left_known = amplicon_end_position(&a->left) != NULL,
       right_known = amplicon_end_position(&a->right) != NULL;
  if (amplicon_end_position(&a->left) == NULL)
    locate_from_inside(self, template, n, !minus, a->left.found,
                       amplicon_end_position(&a->right), &a->left.inner,
                       &a->left.inner_fits);
  if (!right_known)
    locate_from_inside(self, template, n, minus, a->right.found,
                       amplicon_end_position(&a->left), &a->right.inner,
                       &a->right.inner_fits);
  if (!right_known && amplicon_end_position(&a->left) == NULL &&
      amplicon_end_position(&a->right) != NULL)
    locate_from_inside(self, template, n, !minus, a->left.found,
                       amplicon_end_position(&a->right), &a->left.inner,
                       &a->left.inner_fits);
  /* a read of which no end was located by its own probe needs both
     ends: one probe alone can be a chance match of a read which is not
     of the references (such a read is left to its placement) */
  if (!left_known && !right_known &&
      (!a->left.inner.mapped || !a->right.inner.mapped)) {
    a->left.inner.mapped = a->right.inner.mapped = false;
    if (a->left.found || a->right.found)
      locate_by_anchor(self, template, n, minus, a);
    /* (a longer template not anchored is not of the references: the
       termini of a segment are conserved across subtypes, and its two
       end probes alone would place a read of a subtype absent from the
       references, e.g. an H9 HA in an H5N1 sample, on the H5 HA) */
    if (!a->left.inner.mapped && !a->right.inner.mapped &&
        n < REFERENCE_ANCHOR_MIN_PIECES * REFERENCE_ANCHOR_PIECE)
      locate_at_terminus(self, template, n, minus, a);
  }
}
