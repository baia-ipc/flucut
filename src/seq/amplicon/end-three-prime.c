/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "amplicon-analyzer.h"
#include "edlib.h"
#include "edlib-iupac.h"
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
     short by the end of the read over the bases it has; the terminus as
     the primer is ordered (those of the right end are kept
     reverse-complemented, scheme.h) */
  char read[READ_GENOME_WINDOW + 1], term[READ_GENOME_WINDOW + 1],
       ordered[READ_GENOME_WINDOW + 1];
  reversed(outside + n - t, t, read);
  if (primer->end == PRIMER_END_RIGHT)
    primers_reverse_complement(primer->seq + primer->terminus_from,
                               (size_t)tl, ordered);
  else
    memcpy(ordered, primer->seq + primer->terminus_from, (size_t)tl);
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
