/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include <string.h>
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "edlib.h"
#include "edlib-iupac.h"
#include "end-origin.h"
#include "end-three-prime.h"
#include "fasta.h"
#include "iupac.h"
#include "junction.h"
#include "primers.h"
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

/* the <n> bases of the genome beyond the place <hit>, moved by <shift>
   bases away from the template, as the primer reads (on the strand of
   the probe, the base next to the place last) into <out>; false if they
   reach beyond the reference */
static bool genome_beyond(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, long shift, long n, char *out) {
  const fasta_record_t *ref =
      reference_set_fasta(self->refs)->records + hit->ref_index;
  /* on the plus strand: before the place, or after it for a probe of
     the minus strand */
  long first = hit->reverse ? hit->ref_start + 1 + shift :
                              hit->ref_start - shift - n;
  if (first < 0 || first + n > (long)ref->seq_len)
    return false;
  if (hit->reverse)
    reverse_complement(ref->seq + first, (size_t)n, out);
  else
    memcpy(out, ref->seq + first, (size_t)n);
  out[n] = '\0';
  return true;
}

/* the most bases of the PLACE_LIKE_BASES of the genome beyond the place
   <hit> which are those beyond the terminus <terminus> (the conserved
   terminus, which the primer copies), the place moved by up to
   PLACE_LIKE_SHIFT bases either way */
static long place_like_terminus(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, long terminus) {
  reference_hit_t at_terminus = *hit;
  at_terminus.ref_start = terminus;
  char want[PLACE_LIKE_BASES + 1], genome[PLACE_LIKE_BASES + 1];
  if (!genome_beyond(self, &at_terminus, 0, PLACE_LIKE_BASES, want))
    return PLACE_LIKE_BASES;
  long best = 0;
  for (long shift = -PLACE_LIKE_SHIFT; shift <= PLACE_LIKE_SHIFT; shift++) {
    if (!genome_beyond(self, hit, shift, PLACE_LIKE_BASES, genome))
      continue;
    long same = 0;
    for (long i = 0; i < PLACE_LIKE_BASES; i++)
      same += genome[i] == want[i];
    if (same > best)
      best = same;
  }
  return best;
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
  if (flank < FLANK_MIN)
    return ORIGIN_INTERNAL;
  long fewer = place[flank] - cost[flank];
  if (fewer >= FLANK_MARGIN ||
      (fewer >= 1 &&
       place_like_terminus(self, hit, terminus) < PLACE_LIKE_MIN)) {
    hit->ref_start = terminus;
    return ORIGIN_TERMINAL;
  }
  return ORIGIN_INTERNAL;
}

bool end_three_prime_genome_further(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, const char *outside, size_t n,
    size_t span) {
  if (n < span + FURTHER_WINDOW)
    return false;
  long beyond = (long)(n - span);
  long w = (long)span + beyond + FURTHER_SLACK;
  char *genome;
  XMALLOC(genome, (size_t)w + 1);
  bool found = false;
  if (genome_beyond(self, hit, 0, w, genome)) {
    int n_pairs;
    const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
    for (long i = 0; i + FURTHER_WINDOW <= beyond && !found; i++) {
      EdlibAlignResult r = edlibAlign(outside + i, FURTHER_WINDOW, genome,
          (int)w, edlibNewAlignConfig(FURTHER_MAX_EDITS, EDLIB_MODE_HW,
                                      EDLIB_TASK_DISTANCE, pairs, n_pairs));
      found = r.editDistance >= 0;
      edlibFreeAlignResult(r);
    }
  }
  free(genome);
  return found;
}

/* the reverse of the <n> bases of <seq> into <out> */
static void reversed(const char *seq, long n, char *out) {
  for (long i = 0; i < n; i++)
    out[i] = seq[n - 1 - i];
  out[n] = '\0';
}

/* <seq> (<n> bases) with each run of one base written once into <out>
   (a degenerate code joins a run of a base it stands for); returns its
   length */
static long runs_once(const char *seq, long n, char *out) {
  long m = 0;
  for (long i = 0; i < n; i++) {
    const char *a = i > 0 ? iupac_bases(seq[i]) : NULL,
               *b = i > 0 ? iupac_bases(seq[i - 1]) : NULL;
    if (i > 0 && (seq[i] == seq[i - 1] ||
                  (a != NULL && b != NULL && strpbrk(a, b) != NULL)))
      continue;
    out[m++] = seq[i];
  }
  out[m] = '\0';
  return m;
}

/* the edit distance of <query> (<m> bases, all aligned) to the start of
   <target> (<n> bases, the rest of it free) */
static long distance_from_start(const char *query, long m, const char *target,
    long n) {
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  EdlibAlignResult r = edlibAlign(query, (int)m, target, (int)n,
      edlibNewAlignConfig(-1, EDLIB_MODE_SHW, EDLIB_TASK_DISTANCE, pairs,
                          n_pairs));
  long d = r.editDistance;
  edlibFreeAlignResult(r);
  return d;
}

/* the read bases of the match <hit> aligned to the conserved terminus of
   its primer: their number */
static long terminus_bases(const primer_hit_t *hit) {
  long first = hit->terminus_start > hit->start ? hit->terminus_start :
               hit->start;
  long last = hit->terminus_end < hit->end + 1 ? hit->terminus_end :
              hit->end + 1;
  return last > first ? last - first : 0;
}

/* the least edit distance of <query> (<m> bases, read outwards from the
   place) to the genome beyond the place <hit>, the place moved by up to
   READ_GENOME_SHIFT bases either way, over <g> bases of it (-1 if they
   reach beyond the reference); with <runs>, each run of one base
   counted once in both */
static long distance_to_genome(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, const char *query, long m, long g,
    bool runs) {
  char genome[READ_GENOME_WINDOW + 1], rev[READ_GENOME_WINDOW + 1],
       once[READ_GENOME_WINDOW + 1];
  long best = -1;
  for (long shift = -READ_GENOME_SHIFT; shift <= READ_GENOME_SHIFT;
       shift++) {
    if (!genome_beyond(self, hit, shift, g, genome))
      continue;
    reversed(genome, g, rev);
    long n = runs ? runs_once(rev, g, once) : g;
    long d = distance_from_start(query, m, runs ? once : rev, n);
    if (best < 0 || d < best)
      best = d;
  }
  return best;
}

/* the terminus of <primer> as the primer is ordered into <out> (those of
   the right end are kept reverse-complemented, scheme.h); its length */
static long ordered_terminus(const primer_t *primer, char *out) {
  long tl = (long)primer->terminus_len;
  if (primer->end == PRIMER_END_RIGHT)
    primers_reverse_complement(primer->seq + primer->terminus_from,
                               (size_t)tl, out);
  else
    memcpy(out, primer->seq + primer->terminus_from, (size_t)tl);
  out[tl] = '\0';
  return tl;
}

/* the place of the end <ref> in the reference <r> of its segment: its
   own place, or that of its probe <probe> (<len> bases) in another
   reference (end_origin_place_in()); false if there is none */
static bool place_in(const amplicon_analyzer_t *self,
    const reference_hit_t *ref, size_t r, const char *probe, size_t len,
    reference_hit_t *place) {
  if (r == ref->ref_index) {
    *place = *ref;
    return true;
  }
  return probe != NULL && len > 0 &&
         end_origin_place_in(self, ref, r, probe, len, place);
}

bool end_three_prime_reads_genome(const amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit,
    const reference_hit_t *ref, const char *outside, size_t n) {
  long t = terminus_bases(hit), tl = (long)primer->terminus_len;
  if (t < READ_GENOME_MIN_BASES || t > (long)n ||
      t + READ_GENOME_EXTRA > READ_GENOME_WINDOW ||
      tl + READ_GENOME_EXTRA > READ_GENOME_WINDOW)
    return false;
  /* the read, the terminus and the genome read from the place outwards:
     the bases next to the place are compared first, and a primer cut
     short by the end of the read over the bases it has */
  char read[READ_GENOME_WINDOW + 1], term[READ_GENOME_WINDOW + 1],
       ordered[READ_GENOME_WINDOW + 1];
  reversed(outside + n - t, t, read);
  ordered_terminus(primer, ordered);
  reversed(ordered, tl, term);
  long to_primer = distance_from_start(read, t, term, tl);
  long to_genome = distance_to_genome(self, ref, read, t,
                                      t + READ_GENOME_EXTRA, false);
  if (to_genome < 0 || to_primer - to_genome < READ_GENOME_MARGIN)
    return false;
  /* a genome which differs from the terminus only in the length of runs
     of one base: the read does not tell them apart */
  long m = runs_once(term, tl, ordered);
  return distance_to_genome(self, ref, ordered, m, tl + READ_GENOME_EXTRA,
                            true) != 0;
}

/* whether the genome beyond the place <hit> matches the last
   SITE_END_BASES bases of the primer terminus <ordered> (<tl> bases) at
   SITE_END_MIN_SAME or more of them, the place moved by up to
   SITE_END_SHIFT bases either way */
static bool site_end_matches(const amplicon_analyzer_t *self,
    const reference_hit_t *hit, const char *ordered, long tl) {
  const char *end = ordered + tl - SITE_END_BASES;
  char genome[SITE_END_BASES + 1];
  for (long shift = -SITE_END_SHIFT; shift <= SITE_END_SHIFT; shift++) {
    if (!genome_beyond(self, hit, shift, SITE_END_BASES, genome))
      continue;
    long same = 0;
    for (long i = 0; i < SITE_END_BASES; i++) {
      const char *a = iupac_bases(end[i]), *b = iupac_bases(genome[i]);
      same += a != NULL && b != NULL && strpbrk(a, b) != NULL;
    }
    if (same >= SITE_END_MIN_SAME)
      return true;
  }
  return false;
}

/* the genome beyond <place> against the 3' end of the primer
   (site_end_matches()) at the place where the first SITE_ANCHOR_BASES
   bases of <probe> (<len> bases, read from the primer into the
   template) align best, within SITE_ANCHOR_SPAN bases of <place>: 1 if
   it matches, 0 if not, -1 if those bases differ from the reference
   there by more than SITE_ANCHOR_MAX_DIFFERENCES (the sample differs
   from the reference beside the site, which does not tell) */
static int anchored_site_end(const amplicon_analyzer_t *self,
    const reference_hit_t *place, const char *probe, size_t len,
    const char *ordered, long tl) {
  if (probe == NULL || len < SITE_ANCHOR_BASES)
    return site_end_matches(self, place, ordered, tl) ? 1 : 0;
  long best = -1, cost[FLANK_MAX + 1], at[2 * SITE_ANCHOR_SPAN + 1];
  size_t n_at = 0;
  for (long d = -SITE_ANCHOR_SPAN; d <= SITE_ANCHOR_SPAN; d++) {
    reference_hit_t h = *place;
    h.ref_start += d;
    if (h.ref_start < 0 || h.ref_start >= h.ref_len)
      continue;
    flank_costs_at(self, probe, SITE_ANCHOR_BASES, &h, h.ref_start, cost);
    if (best < 0 || cost[SITE_ANCHOR_BASES] < best) {
      best = cost[SITE_ANCHOR_BASES];
      n_at = 0;
    }
    if (cost[SITE_ANCHOR_BASES] == best)
      at[n_at++] = d;
  }
  if (best < 0 || best > SITE_ANCHOR_MAX_DIFFERENCES)
    return -1;
  for (size_t i = 0; i < n_at; i++) {
    reference_hit_t h = *place;
    h.ref_start += at[i];
    if (site_end_matches(self, &h, ordered, tl))
      return 1;
  }
  return 0;
}

bool end_three_prime_site_primes(const amplicon_analyzer_t *self,
    const primer_t *primer, const reference_hit_t *ref, const char *probe,
    size_t len) {
  char ordered[READ_GENOME_WINDOW + 1];
  if ((long)primer->terminus_len > READ_GENOME_WINDOW ||
      (long)primer->terminus_len < SITE_END_BASES)
    return true;
  long tl = ordered_terminus(primer, ordered);
  for (size_t r = 0; r < reference_set_size(self->refs); r++) {
    reference_hit_t place;
    if (place_in(self, ref, r, probe, len, &place) &&
        anchored_site_end(self, &place, probe, len, ordered, tl) != 0)
      return true;
  }
  return false;
}

/* whether the whole terminus <ordered> (<tl> bases) of a primer is found
   within WHOLE_MAX_EDITS edits in the read bases beside the place, the
   last of <outside> (<n> bases) and the first WHOLE_INTO_PROBE of
   <probe> (<len> bases); terminus bases cut off by the end of the read
   are counted as edits */
static bool whole_terminus(const char *ordered, long tl, const char *outside,
    size_t n, const char *probe, size_t len) {
  long w = (long)n < tl + WHOLE_BESIDE_EXTRA ? (long)n :
           tl + WHOLE_BESIDE_EXTRA;
  long k = probe == NULL ? 0 : (long)len < WHOLE_INTO_PROBE ? (long)len :
           WHOLE_INTO_PROBE;
  if (w + k == 0)
    return tl <= WHOLE_MAX_EDITS;
  char target[READ_GENOME_WINDOW + WHOLE_BESIDE_EXTRA + WHOLE_INTO_PROBE];
  memcpy(target, outside + n - w, (size_t)w);
  memcpy(target + w, probe, (size_t)k);
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  EdlibAlignResult r = edlibAlign(ordered, (int)tl, target, (int)(w + k),
      edlibNewAlignConfig(-1, EDLIB_MODE_HW, EDLIB_TASK_DISTANCE, pairs,
                          n_pairs));
  long d = r.editDistance;
  edlibFreeAlignResult(r);
  return d <= WHOLE_MAX_EDITS;
}

/* whether the read bases of the match <hit> aligned to the terminus
   <ordered> (<tl> bases) are as close to the genome beyond the place
   <ref>, in some reference of the segment, as to the terminus, or closer;
   <probe> (<len> bases) locates the place in the other references */
static bool genome_as_close(const amplicon_analyzer_t *self,
    const char *ordered, long tl, const primer_hit_t *hit,
    const reference_hit_t *ref, const char *outside, size_t n,
    const char *probe, size_t len) {
  long t = terminus_bases(hit);
  if (t < READ_GENOME_MIN_BASES || t > (long)n ||
      t + READ_GENOME_EXTRA > READ_GENOME_WINDOW)
    return false;
  char read[READ_GENOME_WINDOW + 1], term[READ_GENOME_WINDOW + 1];
  reversed(outside + n - t, t, read);
  reversed(ordered, tl, term);
  long to_primer = distance_from_start(read, t, term, tl);
  for (size_t r = 0; r < reference_set_size(self->refs); r++) {
    reference_hit_t place;
    if (!place_in(self, ref, r, probe, len, &place))
      continue;
    long to_genome = distance_to_genome(self, &place, read, t,
                                        t + READ_GENOME_EXTRA, false);
    if (to_genome >= 0 && to_genome <= to_primer)
      return true;
  }
  return false;
}

bool end_three_prime_place_unknown(const amplicon_analyzer_t *self,
    const primer_t *primer, const primer_hit_t *hit,
    const reference_hit_t *ref, const char *outside, size_t n,
    const char *probe, size_t len) {
  char ordered[READ_GENOME_WINDOW + 1];
  long tl = (long)primer->terminus_len;
  if (tl + READ_GENOME_EXTRA > READ_GENOME_WINDOW)
    return false;
  ordered_terminus(primer, ordered);
  return !whole_terminus(ordered, tl, outside, n, probe, len) ||
         genome_as_close(self, ordered, tl, hit, ref, outside, n, probe, len);
}

void end_three_prime_apply_place_unknown(amplicon_t *a) {
  /* the position of the right end stays, as for an end located from
     inside: it places the read */
  if (a->right.found && a->right.place_unknown &&
      a->right.origin == ORIGIN_INTERNAL) {
    a->right.origin = ORIGIN_UNKNOWN;
    if (a->right.ref.mapped) {
      a->right.inner = a->right.ref;
      a->right.ref.mapped = false;
    }
  }
  if (a->facing.found && a->facing.place_unknown &&
      a->facing.origin == ORIGIN_INTERNAL) {
    a->facing.origin = ORIGIN_UNKNOWN;
    a->facing.ref.mapped = false;
  }
}
