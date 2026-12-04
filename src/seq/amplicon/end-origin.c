/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include <ctype.h>
#include <string.h>
#include "fasta.h"
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "end-origin.h"
#include "junction.h"
#include "sequtil.h"

/* the fewest bases outside a match, continuing the reference, which make
   a match as close to the reference as to the primer genome sequence */
#define GENOME_MIN_OUTSIDE 8

/* the share of the bases outside a match which may differ from the
   reference, beyond the errors of the match, for the match and those
   bases to continue the reference: the bases outside a real primer (its
   tail, an adapter) differ at about three in four */
#define GENOME_MAX_DIFFERENCE 0.4

/* the bases of the primer <p> beyond the conserved terminus of its end
   (a segment-specific primer of influenza B), which the probe begins
   after */
static long specific_bases(const primer_t *p) {
  const char *conserved = p->virus == VIRUS_B ?
      (p->end == PRIMER_END_LEFT ? PRIMERS_TERMINUS_B_9 :
                                   PRIMERS_TERMINUS_B_10) :
      (p->end == PRIMER_END_LEFT ? PRIMERS_TERMINUS_12_R :
                                   PRIMERS_TERMINUS_13);
  long extra = (long)p->terminus_len - (long)strlen(conserved);
  return extra > 0 ? extra : 0;
}

/* the differences between the first <m> bases of <probe> and the
   reference <ref> read from <pos>: forwards on its plus strand, or, if
   <reverse>, backwards on its minus strand; a position outside the
   reference differs */
static long differences_at(const char *probe, const fasta_record_t *ref,
    long pos, bool reverse, long m) {
  long d = 0;
  for (long i = 0; i < m; i++) {
    long at = reverse ? pos - i : pos + i;
    if (at < 0 || at >= (long)ref->seq_len) {
      d++;
      continue;
    }
    char b[2] = {ref->seq[at], '\0'};
    if (reverse)
      reverse_complement(ref->seq + at, 1, b);
    if (toupper((unsigned char)b[0]) != toupper((unsigned char)probe[i]))
      d++;
  }
  return d;
}

bool end_origin_flank_at_terminus(const amplicon_analyzer_t *self,
    const char *probe, size_t len, reference_hit_t *hit) {
  if ((long)len < JUNCTION_FLANK_BASES)
    return false;
  const fasta_record_t *ref =
      reference_set_fasta(self->refs)->records + hit->ref_index;
  long first, last;
  reference_set_template_bounds(self->refs, hit->ref_index, &first, &last);
  long terminus = hit->reverse ? last : first;
  if (differences_at(probe, ref, terminus, hit->reverse,
                     JUNCTION_FLANK_BASES) > JUNCTION_FLANK_MAX_DIFFERENCES ||
      differences_at(probe, ref, hit->ref_start, hit->reverse,
                     JUNCTION_FLANK_BASES) < JUNCTION_SITE_MIN_DIFFERENCES)
    return false;
  long rest = hit->reverse ? hit->ref_start - JUNCTION_FLANK_BASES :
                             hit->ref_start + JUNCTION_FLANK_BASES;
  if (differences_at(probe + JUNCTION_FLANK_BASES, ref, rest, hit->reverse,
                     (long)len - JUNCTION_FLANK_BASES) >
      JUNCTION_REST_MAX_DIFFERENCES)
    return false;
  hit->ref_start = terminus;
  return true;
}

end_origin_t end_origin_of(const amplicon_analyzer_t *self,
    const primer_t *primer, const reference_hit_t *hit) {
  long d = reference_set_terminus_distance(self->refs, hit) -
           specific_bases(primer);
  return d <= self->terminal_window ? ORIGIN_TERMINAL : ORIGIN_INTERNAL;
}

/* the differences between the last <n> bases of <outside> (read towards
   the probe at <ref>) and the reference before the probe */
static long outside_differences(amplicon_analyzer_t *self,
    const char *outside, size_t total, size_t n,
    const reference_hit_t *ref) {
  if (!ref->reverse)
    return junction_flank_differences(self->refs, outside + total - n, n,
                                      ref->ref_index, ref->ref_start - 1,
                                      true);
  /* on the plus strand of the reference the bases follow the probe */
  XCHECKSPACEINC(self->skipped, &self->skipped_cap, n + 1, 256);
  reverse_complement(outside + total - n, n, self->skipped);
  self->skipped[n] = '\0';
  return junction_flank_differences(self->refs, self->skipped, n,
                                    ref->ref_index, ref->ref_start + 1,
                                    false);
}

const char* end_origin_outside(amplicon_analyzer_t *self, const char *seq,
    size_t len, const primer_hit_t *hit, bool right, bool minus,
    size_t *n) {
  long first = right ? hit->start : hit->start - END_ORIGIN_MAX_OUTSIDE;
  long last = right ? hit->end + END_ORIGIN_MAX_OUTSIDE : hit->end;
  if (first < 0)
    first = 0;
  if (last > (long)len - 1)
    last = (long)len - 1;
  *n = (size_t)(last - first + 1);
  /* in the read as given: mirrored for a read of the minus strand */
  const char *bases = seq + (minus ? (long)len - 1 - last : first);
  /* read towards the probe: the bases of the left end as they are in the
     analyzed orientation, those of the right end reverse-complemented;
     for a read of the minus strand, the other way round */
  if (right == minus)
    return bases;
  XCHECKSPACEINC(self->outside, &self->outside_cap, *n + 1, 256);
  reverse_complement(bases, *n, self->outside);
  self->outside[*n] = '\0';
  return self->outside;
}

bool end_origin_not_primer(amplicon_analyzer_t *self,
    const primer_hit_t *hit, end_origin_t origin, const char *outside,
    size_t n, const reference_hit_t *ref) {
  size_t span = (size_t)(hit->end - hit->start + 1);
  if (origin == ORIGIN_TERMINAL)
    return false;
  if (hit->partial && span < AMPLICON_MIN_INSIDE)
    return true;
  if (origin != ORIGIN_INTERNAL || span > n)
    return false;
  long in_match = outside_differences(self, outside, n, span, ref);
  size_t beyond = n - span;
  if (beyond < GENOME_MIN_OUTSIDE)
    return in_match < hit->n_errors;
  long all = outside_differences(self, outside, n, n, ref);
  return (double)all <= (double)hit->n_errors +
                        GENOME_MAX_DIFFERENCE * (double)beyond;
}

/* the origin of the end <end> (a primer of <primers>, the right end of
   the analyzed orientation if <right>) from its position found from
   inside the read, if its own probe was not located */
static void origin_from_inside(amplicon_analyzer_t *self, const char *seq,
    size_t len, bool minus, bool right, const primer_t *primers,
    amplicon_end_t *end) {
  if (!end->found || end->ref.mapped || !end->inner.mapped ||
      !end->inner_fits)
    return;
  end_origin_t origin = end_origin_of(self, primers + end->variant,
                                      &end->inner);
  size_t n;
  const char *out = end_origin_outside(self, seq, len, &end->hit, right,
                                       minus, &n);
  end->origin = end_origin_not_primer(self, &end->hit, origin, out, n,
                                      &end->inner) ?
                ORIGIN_UNKNOWN : origin;
}

void end_origin_from_inside(amplicon_analyzer_t *self, const char *seq,
    size_t len, amplicon_t *a) {
  if (self->refs == NULL)
    return;
  bool minus = a->strand == STRAND_MINUS;
  origin_from_inside(self, seq, len, minus, false, self->scheme->left,
                     &a->left);
  origin_from_inside(self, seq, len, minus, true, self->scheme->right,
                     &a->right);
}
