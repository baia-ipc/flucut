/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include <string.h>
#include "amplicon-analyzer.h"
#include "end-three-prime.h"
#include "fasta.h"
#include "junction.h"
#include "sequtil.h"

/* the costs cost[i] of the first i bases of <probe> (<n> of them, at
   most FLANK_MAX), aligned to the template of the reference of <hit>
   from <anchor> inwards (see junction_flank_costs()) */
static void flank_costs_at(const amplicon_analyzer_t *self,
    const char *probe, long n, const reference_hit_t *hit, long anchor,
    long *cost) {
  char plus[FLANK_MAX + 1];
  /* on the plus strand; for a probe of the minus strand, read backwards
     from the anchor: cost[i] is that of the first i bases of the probe
     either way */
  if (hit->reverse)
    reverse_complement(probe, (size_t)n, plus);
  else
    memcpy(plus, probe, (size_t)n);
  plus[n] = '\0';
  junction_flank_costs(self->refs, plus, (size_t)n, hit->ref_index, anchor,
                       hit->reverse, cost);
}

/* the length of the flank at the terminus beside the primer (see
   end-three-prime.h), of the costs <cost> of the first 0 to <len> bases
   of the probe at the terminus */
static long terminus_flank(long len, const long *cost) {
  long flank = 0, best = 0;
  for (long i = 1; i <= len; i++) {
    long score = i - FLANK_DIFFERENCE_COST * cost[i];
    if (score > best) {
      best = score;
      flank = i;
    }
  }
  return flank;
}

end_origin_t end_three_prime_beside_primer(const amplicon_analyzer_t *self,
    const char *probe, size_t len, reference_hit_t *hit) {
  long n = (long)len < FLANK_MAX ? (long)len : FLANK_MAX;
  if (n < FLANK_MIN)
    return ORIGIN_INTERNAL;
  long first, last;
  reference_set_template_bounds(self->refs, hit->ref_index, &first, &last);
  long terminus = hit->reverse ? last : first;
  long cost[FLANK_MAX + 1], place[FLANK_MAX + 1];
  flank_costs_at(self, probe, n, hit, terminus, cost);
  flank_costs_at(self, probe, n, hit, hit->ref_start, place);
  long flank = terminus_flank(n, cost);
  if (flank >= FLANK_MIN && place[flank] - cost[flank] >= FLANK_MARGIN) {
    hit->ref_start = terminus;
    return ORIGIN_TERMINAL;
  }
  return ORIGIN_INTERNAL;
}
