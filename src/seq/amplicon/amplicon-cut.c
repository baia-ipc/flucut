/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include "amplicon-analyzer.h"
#include "amplicon-cut.h"
#include "end-origin.h"
#include "end-three-prime.h"
#include "primers.h"
#include "reference.h"

/* a value limited to [lo, hi] */
static long clamp(long v, long lo, long hi) {
  return v < lo ? lo : (v > hi ? hi : v);
}

/* the segment of the reference the hit <hit> maps to (0: unknown) */
static int hit_segment(const amplicon_analyzer_t *self,
    const reference_hit_t *hit) {
  if (!hit->mapped || self->ref_segment == NULL)
    return 0;
  return self->ref_segment[hit->ref_index];
}

/*
   Locate the probe <probe> (length <len>) of an end in the references,
   and set the origin of the end accordingly; <primer> is the primer
   found at that end, whose terminus is kept only at a terminal end of
   a segment it binds (see primers.h): a primer which reaches past the
   universal terminus into segment-specific bases writes its own
   sequence at the end of any other segment, as at an internally primed
   end, so those bases are removed there. <outside>: the bases of the
   read from its end to the last base of the primer, <n> of them, read
   towards the probe (see end_origin_not_primer()); <three_prime>: the
   end is a 3' end; returns false if the match is not a primer.
*/
static bool classify_end(amplicon_analyzer_t *self, const primer_t *primer,
    const char *probe, size_t len, size_t template_len,
    const primer_hit_t *hit, const char *outside, size_t n,
    bool three_prime, amplicon_end_t *end) {
  end->place_unknown = false;
  reference_set_locate(self->refs, probe, len, &end->ref);
  end->origin = end->ref.mapped ? end_origin_of(self, primer, &end->ref) :
                ORIGIN_UNKNOWN;
  if (end->origin == ORIGIN_INTERNAL &&
      end_origin_flank_at_terminus(self, probe, template_len, &end->ref))
    end->origin = ORIGIN_TERMINAL;
  /* at the 3' end, the bases beside the primer (end-three-prime.h) */
  if (three_prime && end->origin == ORIGIN_INTERNAL)
    end->origin = end_three_prime_beside_primer(self, probe, template_len,
                                                &end->ref);
  if (end_origin_not_primer(self, primer, hit, end->origin, outside, n,
                            &end->ref, probe, len, three_prime))
    return false;
  /* at the 3' end, the genome further on and the read against the
     genome (end-three-prime.h) */
  if (three_prime && end->origin == ORIGIN_INTERNAL &&
      (end_three_prime_genome_further(self, &end->ref, outside, n,
           (size_t)(hit->end - hit->start + 1)) ||
       end_three_prime_reads_genome(self, primer, hit, &end->ref, outside, n)))
    return false;
  /* at the 3' end, the genome at the place must be one the primer can
     prime (end-three-prime.h): otherwise the place is not known */
  if (three_prime && end->origin == ORIGIN_INTERNAL &&
      !end_three_prime_site_primes(self, primer, &end->ref, probe, len)) {
    end->origin = ORIGIN_UNKNOWN;
    end->ref.mapped = false;
  }
  /* at the 3' end, whether the read shows the primer at the place
     (end-three-prime.h), applied once the read is placed */
  end->place_unknown = three_prime && end->origin == ORIGIN_INTERNAL &&
      end_three_prime_place_unknown(self, primer, hit, &end->ref, outside, n,
                                    probe, len);
  end->keep_terminus = end->origin == ORIGIN_TERMINAL &&
      primers_binds_segment(primer, hit_segment(self, &end->ref));
  return true;
}

/* an end of which the match is not a primer: no primer was found */
static void drop_primer(amplicon_end_t *end) {
  end->found = false;
  end->origin = ORIGIN_UNKNOWN;
  end->keep_terminus = false;
  end->ref.mapped = false;
}

/*
   Classify the ends of the amplicon <a> found in <seq> (length <len>)
   against the references (see amplicon.h): the probe of the left end is
   the sequence after its primer; that of the right end the reverse
   complement of the sequence before its primer, so that both are read
   from the primer into the template, as the strand the primer started.
   The probes are taken from the bases before the other primer only. A
   match which is not a primer (end-origin.h) is dropped.
*/
void amplicon_classify_ends(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a) {
  long lo = a->left.found ? a->left.hit.end + 1 : 0;
  long hi = a->right.found ? a->right.hit.start : (long)len;
  long avail = hi > lo ? hi - lo : 0;
  long probe_len = (long)reference_set_probe_len(self->refs);
  long n = avail < probe_len ? avail : probe_len;
  /* the template read from the primer inwards, of which the probe is the
     start, for the search of a junction next to the primer */
  long ext = JUNCTION_PROBE_FACTOR * probe_len;
  if (ext > avail)
    ext = avail;
  size_t n_out;
  const char *out;
  if (a->left.found) {
    out = end_origin_outside(self, seq, len, &a->left.hit, false, false,
                             &n_out);
    if (!classify_end(self, self->scheme->left + a->left.variant, seq + lo,
                      (size_t)n, (size_t)ext, &a->left.hit, out, n_out, false,
                      &a->left))
      drop_primer(&a->left);
  }
  if (a->right.found) {
    primers_reverse_complement(seq + hi - ext, (size_t)ext, self->probe);
    self->probe[ext] = '\0';
    out = end_origin_outside(self, seq, len, &a->right.hit, true, false,
                             &n_out);
    if (!classify_end(self, self->scheme->right + a->right.variant,
                      self->probe, (size_t)n, (size_t)ext, &a->right.hit,
                      out, n_out, true, &a->right))
      drop_primer(&a->right);
  }
}

/*
   Whether the conserved terminus of the primer at the end <e> is kept:
   at an end confidently terminal with a primer which binds the segment
   (TRIM_TERMINUS); at any other end (internal, not located, or a primer
   which does not bind the segment) only if asked (keep.internal_primers,
   with TRIM_TERMINUS: without references no end is classified and every
   primer is removed)
*/
static bool primer_kept(const amplicon_end_t *e, trim_policy_t policy,
    keep_settings_t keep) {
  return policy == TRIM_TERMINUS &&
         (e->keep_terminus || keep.internal_primers);
}

/*
   The part of <seq> (length <len>) to keep, in the orientation in which
   the layout was found. Where the primer is kept, its tail and what lies
   outside it are removed, unless keep.tails; where it is removed, they
   go with it (see keep_settings_t). Without keep, an end started by
   internal priming is trimmed as by TRIM_PRIMER, whatever the policy
   (see amplicon.h)
*/
void amplicon_compute_keep(const amplicon_t *a, trim_policy_t policy,
    keep_settings_t keep, size_t len, long *from, long *to) {
  *from = 0;
  *to = (long)len - 1;
  /* the conserved terminus is kept when it is confidently terminal
     (TRIM_TERMINUS and ORIGIN_TERMINAL), and at the other ends only if
     asked: by default an internal or an unlocated end ("cut when
     unsure") has its whole primer removed, so that a primer base never
     reaches the consensus unless the end is known to be a segment
     terminus */
  if (a->left.found) {
    if (!primer_kept(&a->left, policy, keep))
      *from = a->left.hit.end + 1;
    else if (!keep.tails)
      *from = clamp(a->left.hit.terminus_start, 0, (long)len);
  }
  if (a->right.found) {
    if (!primer_kept(&a->right, policy, keep))
      *to = a->right.hit.start - 1;
    else if (!keep.tails)
      *to = clamp(a->right.hit.terminus_end, 0, (long)len) - 1;
  }
  *from = clamp(*from, 0, (long)len);
  *to = clamp(*to, -1, (long)len - 1);
  /* no template between the two primers (a primer dimer): nothing is
     kept, whatever the policy (the termini alone are primer sequence) */
  if (a->left.found && a->right.found &&
      a->right.hit.start <= a->left.hit.end + 1) {
    *from = 1;
    *to = 0;
  }
}

void amplicon_note_kept_termini(amplicon_t *a, trim_policy_t policy,
    size_t len, long from, long to) {
  a->left.terminus_kept = a->right.terminus_kept = 0;
  if (policy != TRIM_TERMINUS || to < from)
    return;
  if (a->left.found && a->left.keep_terminus) {
    long first = a->left.hit.terminus_start;
    if (first < from)
      first = from;
    long n = a->left.hit.end + 1 - first;
    a->left.terminus_kept = n > 0 ? n : 0;
  }
  if (a->right.found && a->right.keep_terminus) {
    long last = a->right.hit.terminus_end;
    if (last > to + 1)
      last = to + 1;
    if (last > (long)len)
      last = (long)len;
    long n = last - a->right.hit.start;
    a->right.terminus_kept = n > 0 ? n : 0;
  }
}

/*
   A read can have a primer of the same end of the scheme at both of its
   ends, one of them reverse-complemented: two amplicons joined without
   a primer between them (see chimera.h), each read from its primer
   towards the junction. Only one of the two is an end of the layout
   found; the other, an end of the layout <other> of the opposite
   orientation, is removed whole with what lies outside it, as it is
   primer sequence all the same: <from> and <to>, the part of the read
   of length <len> to keep in the orientation of <a>, are limited
   accordingly.
*/
/* whether the primer of the left end of <other> faces the layout <a> at
   its right end: no primer of the right end in <a>, and the primer of
   <other> after the left primer of <a> (the positions of <other> are
   mirrored) */
static bool faces_right_end(const amplicon_t *a, const amplicon_t *other,
    long n) {
  return !a->right.found && other->left.found &&
         (!a->left.found || n - 1 - other->left.hit.end > a->left.hit.end);
}

void amplicon_cut_facing_primer(const amplicon_t *a, const amplicon_t *other,
    size_t len, trim_policy_t policy, keep_settings_t keep, long *from,
    long *to) {
  long n = (long)len;
  /* the conserved terminus of such a primer is kept only if asked
     (keep.internal_primers, with TRIM_TERMINUS): the bases are those of
     a primer which does not bind the segment at this end, not the
     template's; its tail and what lies outside it go, unless keep.tails */
  bool kept = policy == TRIM_TERMINUS && keep.internal_primers;
  if (a->facing.found) {
    long start = n - 1 - other->left.hit.end;
    if (kept) {
      start = keep.tails ? n : n - 1 - other->left.hit.terminus_start + 1;
    }
    if (start - 1 < *to)
      *to = start - 1;
  }
  if (!a->left.found && other->right.found) {
    long end = n - 1 - other->right.hit.start;
    if (kept)
      end = keep.tails ? -1 : n - other->right.hit.terminus_end - 1;
    if ((!a->right.found || end < a->right.hit.start) && end + 1 > *from)
      *from = end + 1;
  }
}

void amplicon_note_facing(amplicon_analyzer_t *self, const char *other_seq,
    size_t len, const amplicon_t *other, amplicon_t *a) {
  long n = (long)len;
  a->facing.found = faces_right_end(a, other, n);
  if (!a->facing.found)
    return;
  a->facing.variant = other->left.variant;
  if (self->refs == NULL)
    return;
  /* the probe: the bases after the primer in <other>, up to the left
     primer of <a> (mirrored), read from the primer into the template as
     the probe of a primer of the right end is */
  long lo = other->left.hit.end + 1;
  long hi = a->left.found ? n - 1 - a->left.hit.end : n;
  long avail = hi > lo ? hi - lo : 0;
  long probe_len = (long)reference_set_probe_len(self->refs);
  amplicon_end_t end;
  size_t n_out;
  const char *out = end_origin_outside(self, other_seq, len,
                                       &other->left.hit, false, false,
                                       &n_out);
  long ext = JUNCTION_PROBE_FACTOR * probe_len;
  a->facing.found = classify_end(self,
      self->scheme->left + a->facing.variant, other_seq + lo,
      (size_t)(avail < probe_len ? avail : probe_len),
      (size_t)(avail < ext ? avail : ext), &other->left.hit, out, n_out,
      true, &end);
  a->facing.origin = end.origin;
  a->facing.place_unknown = a->facing.found && end.place_unknown;
  a->facing.ref = end.ref;
}
