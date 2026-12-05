/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <ctype.h>
#include <string.h>
#include "fasta.h"
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "amplicon-ends.h"
#include "end-origin.h"
#include "end-three-prime.h"
#include "junction.h"
#include "reference-segment.h"
#include "sequtil.h"

/* the fewest bases after a match, continuing the reference, by which a
   read runs on past a primer-like site of the genome: a match nearer
   the end of the read is a primer */
#define GENOME_MIN_OUTSIDE 4

/* the most bases after a match compared with the reference */
#define GENOME_COMPARED 12

/* the share of the bases after a match which may differ from the
   reference continuation (edit distance) for them to continue it: the
   sample differs from the reference, and the read has errors; the bases
   after a real primer (its tail, an adapter) differ at about three in
   four */
#define GENOME_MAX_DIFFERENCE 0.25

/* the fewest bases of a primer inside the read, the rest of it
   overhanging the end of the read, for the match to be a primer at an
   internal end (at an end not located, AMPLICON_MIN_INSIDE): fewer are
   most often a read which ends a few bases into a primer-like site of
   the genome (the bases inside are those of the conserved terminus, as
   the outer ones overhang) */
#define INTERNAL_MIN_INSIDE 10

/* the search of the place of a probe in the other references of its
   segment: the slack around the place its own reference gives, and the
   errors allowed (the sample is closer to some of them than to others) */
#define GENOME_RECORD_SLACK 30
#define GENOME_RECORD_MAX_ERROR_RATE 0.25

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

/* the length of the flank at the terminus which begins <probe> (<len>
   bases): its longest prefix whose first i bases have at most
   JUNCTION_FLANK_MAX_DIFFERENCES differences from the template at the
   terminus <terminus> of <ref>, and one more for every
   JUNCTION_FLANK_BASES of them before (a sample differs from a reference
   also near the terminus), ending on a base which agrees */
static long terminus_flank(const char *probe, long len,
    const fasta_record_t *ref, long terminus, bool reverse) {
  long flank = 0, d = 0;
  for (long i = 0; i < len; i++) {
    bool differs = differences_at(probe + i, ref, reverse ? terminus - i :
                                  terminus + i, reverse, 1) > 0;
    if (differs && ++d > JUNCTION_FLANK_MAX_DIFFERENCES +
                         i / JUNCTION_FLANK_BASES)
      break;
    if (!differs)
      flank = i + 1;
  }
  return flank;
}

/* the bases of the flank (the first <flank> of <probe>) next to the
   rest of the probe which continue the reference <ref> from the rest,
   located at <rest_at>: those of the best-scoring extension of the rest
   into the flank, without gaps, a base which agrees scoring
   JUNCTION_EXTEND_MATCH and one which differs JUNCTION_EXTEND_MISMATCH;
   shifted by up to JUNCTION_SITE_SHIFT bases (an indel of the read),
   at the cost of a gap */
static long collinear_bases(const char *probe, long flank,
    const fasta_record_t *ref, long rest_at, bool reverse) {
  long best = 0;
  for (long shift = -JUNCTION_SITE_SHIFT; shift <= JUNCTION_SITE_SHIFT;
       shift++) {
    long score = shift == 0 ? 0 : -JUNCTION_EXTEND_GAP_OPEN -
                 JUNCTION_EXTEND_GAP_EXTEND * (shift < 0 ? -shift : shift);
    long max = 0;
    for (long k = 0; k < flank; k++) {
      long at = reverse ? rest_at + 1 + shift + k : rest_at - 1 - shift - k;
      score += differences_at(probe + flank - 1 - k, ref, at, reverse, 1) ?
               JUNCTION_EXTEND_MISMATCH : JUNCTION_EXTEND_MATCH;
      if (score > max) {
        max = score;
        if (k + 1 > best)
          best = k + 1;
      }
    }
  }
  return best;
}

bool end_origin_flank_at_terminus(const amplicon_analyzer_t *self,
    const char *probe, size_t len, reference_hit_t *hit) {
  const fasta_record_t *ref =
      reference_set_fasta(self->refs)->records + hit->ref_index;
  long first, last;
  reference_set_template_bounds(self->refs, hit->ref_index, &first, &last);
  long terminus = hit->reverse ? last : first;
  long flank = terminus_flank(probe, (long)len, ref, terminus, hit->reverse);
  /* the rest: as many bases of the template after the flank as the
     probe has, if the read has them */
  long rest = (long)reference_set_probe_len(self->refs);
  if (rest > (long)len - flank)
    rest = (long)len - flank;
  if (flank < JUNCTION_FLANK_BASES || rest < JUNCTION_REST_MIN_BASES)
    return false;
  /* the rest of the probe: the other flank, near the place found */
  reference_hit_t other;
  reference_set_locate_near(self->refs, probe + flank, (size_t)rest,
      hit->ref_index, hit->reverse,
      hit->reverse ? hit->ref_start - flank : hit->ref_start + flank,
      flank + JUNCTION_REST_SLACK, JUNCTION_REST_MAX_ERROR_RATE, &other);
  if (!other.mapped)
    return false;
  /* the read runs on from the rest into the flank, collinear with the
     reference, over JUNCTION_COLLINEAR_BASES or more, leaving fewer than
     JUNCTION_FLANK_BASES: at a site of internal priming, the bases next
     to the primer are those of the site, and only the last of them
     differ from the reference (a sample differing there, or bases of
     the primer itself) */
  long collinear = collinear_bases(probe, flank, ref, other.ref_start,
                                   hit->reverse);
  if (collinear >= JUNCTION_COLLINEAR_BASES &&
      flank - collinear < JUNCTION_FLANK_BASES)
    return false;
  /* the flank fits the terminus clearly better than the reference before
     the rest of the probe (shifted by a few bases, for the indels of
     the read): at a site of internal priming which looks like the
     terminus, the flank is the site itself, differing from the reference
     as the sample does */
  long before = other.reverse ? other.ref_start + flank :
                                other.ref_start - flank;
  long at_site = flank;
  for (long shift = -JUNCTION_SITE_SHIFT; shift <= JUNCTION_SITE_SHIFT;
       shift++) {
    long d = differences_at(probe, ref, before + shift, hit->reverse, flank);
    if (d < at_site)
      at_site = d;
  }
  long at_terminus = differences_at(probe, ref, terminus, hit->reverse,
                                    flank);
  long margin = flank / JUNCTION_SITE_DIVISOR > JUNCTION_SITE_MIN_DIFFERENCES ?
                flank / JUNCTION_SITE_DIVISOR : JUNCTION_SITE_MIN_DIFFERENCES;
  if (at_site < at_terminus + margin)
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
   the probe at <ref>) and the reference before the probe: into cost[i]
   (<n> + 1 of them) those of the last i bases */
static void outside_costs(amplicon_analyzer_t *self, const char *outside,
    size_t total, size_t n, const reference_hit_t *ref, long *cost) {
  if (!ref->reverse) {
    junction_flank_costs(self->refs, outside + total - n, n, ref->ref_index,
                         ref->ref_start - 1, true, cost);
    return;
  }
  /* on the plus strand of the reference the bases follow the probe */
  XCHECKSPACEINC(self->skipped, &self->skipped_cap, n + 1, 256);
  reverse_complement(outside + total - n, n, self->skipped);
  self->skipped[n] = '\0';
  junction_flank_costs(self->refs, self->skipped, n, ref->ref_index,
                       ref->ref_start + 1, false, cost);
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

/* whether the match <hit> of <span> bases and the bases after it (in
   <outside>, <n> bases read towards the probe <ref>, the match last)
   continue the reference before the probe: the read runs on past the
   match. Of the bases after the match, up to GENOME_COMPARED, at least
   GENOME_MIN_OUTSIDE are needed. At the 5' end (not <three_prime>), all
   of them with the match, aligned from the probe on, differ from the
   reference by at most the errors of the match as a primer plus
   GENOME_MAX_DIFFERENCE of them. At the 3' end, the read continues the
   reference over the first i bases after the match if these, with the
   match, differ from the reference by at most GENOME_MAX_DIFFERENCE of
   i plus the differences of the match alone, or plus its errors as a
   primer if fewer (a primer-like site of the genome agrees with the
   reference whatever its errors as a primer, which are then no
   allowance for the bases after it); it runs on past the match if it
   does so over GENOME_MIN_OUTSIDE or more bases */
static bool genome_at(amplicon_analyzer_t *self, const primer_hit_t *hit,
    size_t span, const char *outside, size_t n, const reference_hit_t *ref,
    bool three_prime) {
  size_t after = n - span;
  if (after > GENOME_COMPARED)
    after = GENOME_COMPARED;
  if (after < GENOME_MIN_OUTSIDE)
    return false;
  long *cost;
  XMALLOC(cost, sizeof(long) * (span + after + 1));
  outside_costs(self, outside, n, span + after, ref, cost);
  bool runs_on = false;
  if (!three_prime) {
    runs_on = (double)cost[span + after] <= (double)hit->n_errors +
              GENOME_MAX_DIFFERENCE * (double)after;
  } else {
    long match = cost[span] < hit->n_errors ? cost[span] : hit->n_errors;
    for (size_t i = GENOME_MIN_OUTSIDE; i <= after && !runs_on; i++)
      runs_on = (double)cost[span + i] <=
                (double)match + GENOME_MAX_DIFFERENCE * (double)i;
  }
  free(cost);
  return runs_on;
}

bool end_origin_place_in(const amplicon_analyzer_t *self,
    const reference_hit_t *ref, size_t r, const char *probe, size_t len,
    reference_hit_t *other) {
  other->mapped = false;
  if (r == ref->ref_index ||
      !reference_set_same_segment(self->refs, ref->ref_index, r))
    return false;
  reference_set_locate_near(self->refs, probe, len, r, ref->reverse,
      reference_set_position_in(self->refs, ref, r), GENOME_RECORD_SLACK,
      GENOME_RECORD_MAX_ERROR_RATE, other);
  return other->mapped;
}

/* whether the match <hit> of <span> bases and the bases after it
   continue the reference at the place of the probe <ref> in another
   reference of its segment: the probe <probe> (<len> bases) is searched
   there (end_origin_place_in()) */
static bool genome_in_segment(amplicon_analyzer_t *self,
    const primer_hit_t *hit, size_t span, const char *outside, size_t n,
    const reference_hit_t *ref, const char *probe, size_t len,
    bool three_prime) {
  for (size_t r = 0; r < reference_set_size(self->refs); r++) {
    reference_hit_t other;
    if (end_origin_place_in(self, ref, r, probe, len, &other) &&
        genome_at(self, hit, span, outside, n, &other, three_prime))
      return true;
  }
  return false;
}

bool end_origin_not_primer(amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit, end_origin_t origin,
    const char *outside, size_t n, const reference_hit_t *ref,
    const char *probe, size_t len, bool three_prime) {
  size_t span = (size_t)(hit->end - hit->start + 1);
  if (origin == ORIGIN_TERMINAL)
    return false;
  if (hit->partial && span < (origin == ORIGIN_INTERNAL ?
                              INTERNAL_MIN_INSIDE : AMPLICON_MIN_INSIDE))
    return true;
  if (origin != ORIGIN_INTERNAL)
    return false;
  /* the errors the terminus alone is allowed as a primer, whatever the
     tail allows */
  if (hit->terminus_errors >
      amplicon_max_errors_of(self->max_errors, primer->terminus_len))
    return true;
  if (span > n)
    return false;
  if (genome_at(self, hit, span, outside, n, ref, three_prime))
    return true;
  return probe != NULL && len > 0 &&
         genome_in_segment(self, hit, span, outside, n, ref, probe, len,
                           three_prime);
}

/* the probe of an end whose primer match is <hit>: at most the probe
   length of bases inside it, read inwards, in the read <seq> (length
   <len>; <right>, <minus> as in end_origin_outside()); their number
   into <n> */
static const char* end_probe(amplicon_analyzer_t *self, const char *seq,
    size_t len, const primer_hit_t *hit, bool right, bool minus,
    size_t *n) {
  long want = JUNCTION_PROBE_FACTOR *
              (long)reference_set_probe_len(self->refs);
  /* the bases in the analyzed orientation: after the left match, before
     the right one */
  long first = right ? hit->start - want : hit->end + 1;
  long last = right ? hit->start - 1 : hit->end + want;
  if (first < 0)
    first = 0;
  if (last > (long)len - 1)
    last = (long)len - 1;
  *n = last >= first ? (size_t)(last - first + 1) : 0;
  const char *bases = seq + (minus ? (long)len - 1 - last : first);
  /* read inwards: as they are for the left end of a read of the plus
     strand, and for the right end of one of the minus strand */
  if (right == minus)
    return bases;
  XCHECKSPACEINC(self->outside, &self->outside_cap, *n + 1, 256);
  reverse_complement(bases, *n, self->outside);
  self->outside[*n] = '\0';
  return self->outside;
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
  end->origin = end_origin_not_primer(self, primers + end->variant,
                                      &end->hit, origin, out, n,
                                      &end->inner, NULL, 0, right) ?
                ORIGIN_UNKNOWN : origin;
  /* a junction next to the primer (see above), and at the 3' end the
     bases beside the primer (end-three-prime.h) */
  if (end->origin == ORIGIN_INTERNAL) {
    const char *probe = end_probe(self, seq, len, &end->hit, right, minus,
                                  &n);
    if (end_origin_flank_at_terminus(self, probe, n, &end->inner))
      end->origin = ORIGIN_TERMINAL;
    else if (right)
      end->origin = end_three_prime_beside_primer(self, probe, n,
                                                  &end->inner);
  }
  /* the genome further on and the read against the genome
     (end-three-prime.h; the bases outside again, as the probe is in the
     same buffer) */
  if (right && end->origin == ORIGIN_INTERNAL) {
    out = end_origin_outside(self, seq, len, &end->hit, right, minus, &n);
    if (end_three_prime_genome_further(self, &end->inner, out, n,
            (size_t)(end->hit.end - end->hit.start + 1)) ||
        end_three_prime_reads_genome(self, primers + end->variant,
            &end->hit, &end->inner, out, n))
      end->origin = ORIGIN_UNKNOWN;
  }
  /* the genome at the place, one the primer can prime (end-three-prime.h;
     the probe again, in the buffer of the bases outside) */
  if (right && end->origin == ORIGIN_INTERNAL) {
    const char *probe = end_probe(self, seq, len, &end->hit, right, minus,
                                  &n);
    if (!end_three_prime_site_primes(self, primers + end->variant,
                                     &end->inner, probe, n))
      end->origin = ORIGIN_UNKNOWN;
  }
  /* whether the read shows the primer at the place (end-three-prime.h;
     the probe copied, as the bases outside share its buffer) */
  if (right && end->origin == ORIGIN_INTERNAL) {
    size_t m;
    const char *probe = end_probe(self, seq, len, &end->hit, right, minus,
                                  &m);
    char *copy;
    XMALLOC(copy, m + 1);
    memcpy(copy, probe, m);
    copy[m] = '\0';
    out = end_origin_outside(self, seq, len, &end->hit, right, minus, &n);
    end->place_unknown = end_three_prime_place_unknown(self,
        primers + end->variant, &end->hit, &end->inner, out, n, copy, m);
    free(copy);
  }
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
