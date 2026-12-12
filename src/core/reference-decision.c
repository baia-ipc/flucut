/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdint.h>
#include "alloc.h"
#include "reference-decision.h"
#include "segments.h"


/* the reference with most votes among the <n> references of the segment
   <s> (of references with as many votes, the first), SIZE_MAX if the
   segment has none; their number and their votes are stored in
   <n_refs> and <total> */
size_t reference_segment_best(const int *segment, const size_t *votes,
    size_t n, int s, size_t *n_refs, size_t *total) {
  size_t best = SIZE_MAX;
  *n_refs = 0;
  *total = 0;
  for (size_t i = 0; i < n; i++) {
    if (segment[i] != s)
      continue;
    if (best == SIZE_MAX || votes[i] > votes[best])
      best = i;
    (*n_refs)++;
    *total += votes[i];
  }
  return best;
}

/* whether the segment whose leading subtype (or reference, where the
   references have none) has <best_votes> of the <total> votes of the
   segment is clear */
static bool segment_is_clear(size_t best_votes, size_t total) {
  return best_votes >= AUTO_REFERENCE_MIN_VOTES &&
         auto_settings_clear_lead(best_votes, total);
}

/* The subtype with most votes among the references of the segment <s>,
   and its votes (in <lead_votes>): the votes of the references of a
   subtype are counted together, as several references of one subtype
   (its lineages of different decades, hosts and places) share them,
   and one reference of another subtype would otherwise lead with
   fewer. -1 if no reference of the segment has a subtype; the votes of
   the references without one are left out of <lead_votes>. */
static int segment_subtype_lead(const int *segment, const int *subtype,
    const size_t *votes, size_t n, int s, size_t *lead_votes) {
  int lead = -1;
  *lead_votes = 0;
  if (subtype == NULL)
    return -1;
  for (size_t i = 0; i < n; i++) {
    if (segment[i] != s || subtype[i] < 0)
      continue;
    size_t sum = 0;
    for (size_t j = 0; j < n; j++)
      if (segment[j] == s && subtype[j] == subtype[i])
        sum += votes[j];
    if (lead < 0 || sum > *lead_votes) {
      lead = subtype[i];
      *lead_votes = sum;
    }
  }
  return lead;
}

/* the reference with most votes among those of the segment <s> with the
   subtype <sub> (of references with as many votes, the first),
   SIZE_MAX if there is none */
static size_t subtype_best(const int *segment, const int *subtype,
    const size_t *votes, size_t n, int s, int sub) {
  size_t best = SIZE_MAX;
  for (size_t i = 0; i < n; i++) {
    if (segment[i] != s || subtype[i] != sub)
      continue;
    if (best == SIZE_MAX || votes[i] > votes[best])
      best = i;
  }
  return best;
}

/* The reference to use for the segment <s>: in the HA and the NA, the
   one with most votes among those of the subtype with most votes in
   the segment; in the other segments, and where the references have
   no subtype, the one with most votes. In the HA and the NA the subtype
   decides first, because the lineages of one subtype share the votes
   of their subtype and one reference of another subtype would
   otherwise lead with fewer. The other segments are not counted by
   subtype: their sequence does not follow the subtype of the isolate
   (the segments are exchanged between viruses of different subtypes),
   and a subtype with many references would gather the votes of all of
   them and win over a single reference closer to the reads.

   <lead> and <lead_votes> take the subtype and its votes (the
   reference's own votes where there is no subtype), <total> the votes
   of the segment and <clear> whether the lead is clear (see
   segment_is_clear()). SIZE_MAX if the segment has fewer than two
   references. */
size_t reference_segment_choice(const int *segment, const int *subtype,
    const size_t *votes, size_t n, int s, int *lead, size_t *lead_votes,
    size_t *total, bool *clear) {
  size_t n_refs;
  size_t best = reference_segment_best(segment, votes, n, s, &n_refs,
                                       total);
  *lead = -1;
  *lead_votes = 0;
  *clear = false;
  if (best == SIZE_MAX || n_refs < 2)
    return SIZE_MAX;
  if (s == AUTO_REFERENCE_HA || s == AUTO_REFERENCE_NA)
    *lead = segment_subtype_lead(segment, subtype, votes, n, s, lead_votes);
  if (*lead < 0) {
    /* (the subtype of the reference itself: the clear segments give the
       subtype the others follow, see auto_settings_common_subtype) */
    if (subtype != NULL)
      *lead = subtype[best];
    *lead_votes = votes[best];
    *clear = segment_is_clear(votes[best], *total);
    return best;
  }
  *clear = segment_is_clear(*lead_votes, *total);
  return subtype_best(segment, subtype, votes, n, s, *lead);
}

int auto_settings_common_subtype(const int *segment, const int *subtype,
    const size_t *votes, size_t n) {
  if (subtype == NULL)
    return -1;
  /* the subtype of each clear segment and its votes there */
  int chosen[SEGMENTS_N + 1];
  size_t chosen_votes[SEGMENTS_N + 1];
  for (int s = 1; s <= SEGMENTS_N; s++) {
    int lead = -1;
    size_t lead_votes = 0, total;
    bool clear = false;
    size_t pick = reference_segment_choice(segment, subtype, votes, n, s,
                                           &lead, &lead_votes, &total, &clear);
    chosen[s] = pick != SIZE_MAX && clear ? lead : -1;
    chosen_votes[s] = pick != SIZE_MAX && clear ? lead_votes : 0;
  }
  /* the subtype of most clear segments; then the one with most votes in
     them; then the one of the first segment */
  int common = -1;
  size_t common_segments = 0, common_votes = 0;
  for (int s = 1; s <= SEGMENTS_N; s++) {
    if (chosen[s] < 0)
      continue;
    size_t n_segments = 0, n_votes = 0;
    for (int s2 = 1; s2 <= SEGMENTS_N; s2++) {
      if (chosen[s2] == chosen[s]) {
        n_segments++;
        n_votes += chosen_votes[s2];
      }
    }
    if (n_segments > common_segments ||
        (n_segments == common_segments && n_votes > common_votes)) {
      common = chosen[s];
      common_segments = n_segments;
      common_votes = n_votes;
    }
  }
  return common;
}

/* the reference of the subtype <common> to use for the segment <s>,
   whose reference with most votes is <best>: the one with most votes
   among those which are possible choices (all with too few votes, the
   close contenders otherwise); SIZE_MAX if there is none */
static size_t follow_common(const int *segment, const int *subtype,
    const size_t *votes, size_t n, int s, size_t best, int common) {
  /* (the HA and the NA make the subtype: they are chosen by their own
     reads only, never after the other segments) */
  if (common < 0 || s == AUTO_REFERENCE_HA || s == AUTO_REFERENCE_NA)
    return SIZE_MAX;
  bool few = votes[best] < AUTO_REFERENCE_MIN_VOTES;
  size_t chosen = SIZE_MAX;
  for (size_t i = 0; i < n; i++) {
    if (segment[i] != s || subtype[i] != common)
      continue;
    if (!few && (double)votes[i] <
                AUTO_REFERENCE_CLOSE_SHARE * (double)votes[best])
      continue;
    if (chosen == SIZE_MAX || votes[i] > votes[chosen])
      chosen = i;
  }
  return chosen;
}

/* Limit the references allowed in the segment <s> to AUTO_REFERENCE_MAX_KEPT:
   the chosen one <chosen> and those allowed with most votes (an allowed
   reference without votes is dropped when it does not fit; where no
   reference has a vote, nothing tells them apart and none is dropped). */
static void limit_kept(const int *segment, const size_t *votes, size_t n,
    int s, size_t chosen, bool *allowed) {
  size_t n_allowed = 0, total = 0;
  for (size_t i = 0; i < n; i++) {
    if (segment[i] != s)
      continue;
    total += votes[i];
    n_allowed += allowed[i] ? 1 : 0;
  }
  if (n_allowed <= AUTO_REFERENCE_MAX_KEPT || total == 0)
    return;
  bool *keep;
  XCALLOC(keep, n, sizeof(bool));
  keep[chosen] = true;
  size_t kept = 1;
  while (kept < AUTO_REFERENCE_MAX_KEPT) {
    size_t best = SIZE_MAX;
    for (size_t i = 0; i < n; i++)
      if (segment[i] == s && allowed[i] && !keep[i] && votes[i] > 0 &&
          (best == SIZE_MAX || votes[i] > votes[best]))
        best = i;
    if (best == SIZE_MAX)
      break;
    keep[best] = true;
    kept++;
  }
  for (size_t i = 0; i < n; i++)
    if (segment[i] == s)
      allowed[i] = keep[i];
  free(keep);
}

size_t auto_settings_decide_references(const int *segment,
    const int *subtype, const size_t *votes, size_t n, bool *allowed) {
  return auto_settings_decide_chosen(segment, subtype, votes, n, allowed,
                                     NULL);
}

size_t auto_settings_decide_chosen(const int *segment, const int *subtype,
    const size_t *votes, size_t n, bool *allowed, bool *chosen_refs) {
  size_t undecided = 0;
  int common = auto_settings_common_subtype(segment, subtype, votes, n);
  for (size_t i = 0; i < n; i++) {
    allowed[i] = true;
    if (chosen_refs != NULL)
      chosen_refs[i] = false;
  }
  for (int s = 1; s <= SEGMENTS_N; s++) {
    size_t n_refs, total;
    size_t best = reference_segment_best(segment, votes, n, s, &n_refs,
                                         &total);
    if (n_refs < 2)
      continue;
    int lead = -1;
    size_t lead_votes = 0, unused;
    bool clear = false;
    size_t chosen = reference_segment_choice(segment, subtype, votes, n, s,
                                             &lead, &lead_votes, &unused,
                                             &clear);
    /* the subtype the references kept must have (-1: any) */
    int pool = s == AUTO_REFERENCE_HA || s == AUTO_REFERENCE_NA ? lead : -1;
    bool few = false;
    if (!clear) {
      /* as the clear segments, if possible; otherwise the reference of
         the leading subtype, as more reads would not change the
         shares; with too few votes there is no choice */
      size_t follow = follow_common(segment, subtype, votes, n, s, best,
                                    common);
      if (follow != SIZE_MAX) {
        chosen = follow;
        few = votes[best] < AUTO_REFERENCE_MIN_VOTES;
        if (few)
          pool = common;
      } else if (lead_votes < AUTO_REFERENCE_MIN_VOTES) {
        undecided++;
        continue;
      }
    }
    for (size_t i = 0; i < n; i++)
      if (segment[i] == s)
        allowed[i] = i == chosen ||
                     ((pool < 0 || subtype[i] == pool) &&
                      (few || auto_settings_close(votes[i], votes[chosen])));
    limit_kept(segment, votes, n, s, chosen, allowed);
    if (chosen_refs != NULL)
      chosen_refs[chosen] = true;
  }
  return undecided;
}

bool auto_settings_kmers_only(size_t tried, size_t located) {
  return tried >= AUTO_REFERENCE_MIN_PROBES &&
         (double)located < AUTO_REFERENCE_MIN_LOCATED * (double)tried;
}

bool auto_settings_close(size_t ref_votes, size_t chosen_votes) {
  return (double)ref_votes >= AUTO_REFERENCE_CLOSE_SHARE *
                              (double)chosen_votes;
}

bool auto_settings_clear_lead(size_t best_votes, size_t segment_votes) {
  return (double)best_votes >=
         AUTO_REFERENCE_MIN_SHARE * (double)segment_votes;
}
