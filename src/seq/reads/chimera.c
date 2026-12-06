/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "chimera.h"
#include "reference-segment.h"
#include "fasta.h"
#include "junction.h"
#include "primers.h"
#include "terminus-matches.h"

struct chimera_finder_t {
  terminus_matches_t *termini;
  long window;
  reference_set_t *refs;
  /* the bases next to a match, on the plus strand of the reference */
  char *bases;
  size_t bases_cap;
};

chimera_finder_t* chimera_finder_new(const scheme_t *scheme,
    double max_errors, long window) {
  assert(scheme != NULL);
  assert(window >= 0);
  chimera_finder_t *self;
  XMALLOC(self, sizeof(chimera_finder_t));
  self->termini = terminus_matches_new(scheme, max_errors);
  self->window = window;
  self->refs = NULL;
  self->bases = NULL;
  self->bases_cap = 0;
  return self;
}

void chimera_finder_restrict_virus(chimera_finder_t *self,
    virus_set_t types) {
  assert(self != NULL);
  terminus_matches_restrict_virus(self->termini, types);
}

void chimera_finder_use_references(chimera_finder_t *self,
    reference_set_t *refs) {
  assert(self != NULL);
  assert(refs != NULL);
  self->refs = refs;
}

void chimera_finder_delete(chimera_finder_t *self) {
  if (self == NULL)
    return;
  terminus_matches_delete(self->termini);
  free(self->bases);
  free(self);
}

/* locate in the references the bases of <seq> (length <len>) from
   <from> to <to> - 1, limited to the read (at most a probe of them) */
static void locate(chimera_finder_t *self, const char *seq, size_t len,
    long from, long to, reference_hit_t *hit) {
  hit->mapped = false;
  if (from < 0)
    from = 0;
  if (to > (long)len)
    to = (long)len;
  if (to - from >= REFERENCE_MIN_PROBE_LEN)
    reference_set_locate(self->refs, seq + from, (size_t)(to - from), hit);
}

/*
   Whether two probes of a read, <a> and then <b>, whose first bases
   are <in_read> bases apart, are located on the same segment and
   strand, at the distance they have in the read, give or take
   <tolerance>, or farther apart in the same order: the read then lacks
   bases of the reference between them (an internal deletion, see
   amplicon.h), and is one template all the same. The two can lie on
   two references of the segment, as several can be kept for a sample
   (auto_settings_choose_references()), each probe on the one it
   matches best: <b> is then taken to the reference of <a>
   (reference_set_position_in()).
*/
static bool is_continuous(const reference_set_t *refs,
    const reference_hit_t *a, const reference_hit_t *b, long in_read,
    long tolerance) {
  if (!a->mapped || !b->mapped || a->reverse != b->reverse ||
      !reference_set_one_segment(refs, a->ref_index, b->ref_index))
    return false;
  long b_start = b->ref_index == a->ref_index ? b->ref_start :
                 reference_set_position_in(refs, b, a->ref_index);
  long in_ref = b->reverse ? a->ref_start - b_start :
                b_start - a->ref_start;
  return in_ref - in_read >= -tolerance;
}

/*
   The number of the <n> bases of the outer side of a match (of
   <match_len> bases) which continues_reference() compares, when the
   reference has <left> bases from the anchor outwards: only those
   <left>, if they still hold a whole probe (<probe>) beyond the match.
   A read which runs through the match to the end of its segment goes on
   with the primer of that end and its tail, which no reference holds:
   the bases past the end of the reference tell nothing about whether
   the read follows it. With less than a probe beyond the match, the
   bases of the reference are too few to tell another amplicon from the
   segment (e.g. a match at the terminus of the segment, followed by
   another amplicon), and all <n> are compared.
*/
static long compared_len(long n, long left, long match_len, long probe) {
  return n > left && left - match_len >= probe ? left : n;
}

/*
   Whether the bases on the other side of the match <m> continue the
   reference of <inner> (the probe of the amplicon side, which mapped):
   they are aligned to that reference, from where the probe lies,
   outwards across the match (CHIMERA_OUTER_PROBES probes of them, the
   bases of the match included, which belong to the segment if the read
   runs through them). The read then runs through the match.

   Where the reference ends before those bases, only the bases it has
   are compared (compared_len()).

   The alignment tolerates the differences of a sample from its
   reference and the errors of a read (CHIMERA_MAX_DIFFERENCE), which a
   search of those bases in the references does not: a probe of a sample
   far from every reference is often not located at all, and the absence
   of a location is no evidence that the read stops there. Bases of
   another amplicon, which do not belong next to the probe, differ far
   more.
*/
static bool continues_reference(chimera_finder_t *self, const char *seq,
    size_t len, const terminus_match_t *m, const reference_hit_t *inner) {
  long probe = (long)reference_set_probe_len(self->refs);
  long match_len = m->to - m->from + 1;
  long from, to, anchor;
  bool backwards;
  if (m->start) {
    /* the amplicon side is after the match: the bases before it, with
       those of the match, end where the probe begins */
    to = m->to + 1;
    from = to - CHIMERA_OUTER_PROBES * probe - match_len;
    if (from < 0)
      from = 0;
    anchor = inner->reverse ? inner->ref_start + 1 : inner->ref_start - 1;
    backwards = !inner->reverse;
  } else {
    /* the amplicon side is before the match: the bases from the match
       on begin where the probe ends */
    from = m->from;
    to = from + CHIMERA_OUTER_PROBES * probe + match_len;
    if (to > (long)len)
      to = (long)len;
    anchor = inner->reverse ? inner->ref_start - probe :
             inner->ref_start + probe;
    backwards = inner->reverse;
  }
  long ref_len = (long)reference_set_fasta(self->refs)->
      records[inner->ref_index].seq_len;
  long left = backwards ? anchor + 1 : ref_len - anchor;
  long n = compared_len(to - from, left, match_len, probe);
  if (m->start)
    from = to - n;
  else
    to = from + n;
  if (n < REFERENCE_MIN_PROBE_LEN)
    return false;   /* too few bases to tell */
  const char *plus = seq + from;
  if (inner->reverse) {
    XCHECKSPACEINC(self->bases, &self->bases_cap, (size_t)n + 1, 256);
    primers_reverse_complement(seq + from, (size_t)n, self->bases);
    self->bases[n] = '\0';
    plus = self->bases;
  }
  long differences = junction_flank_differences(self->refs, plus, (size_t)n,
      inner->ref_index, anchor, backwards);
  return (double)differences <= CHIMERA_MAX_DIFFERENCE * (double)n;
}

/*
   Whether the read stops at the match <m> (see chimera.h): the bases on
   the amplicon side of the match (a whole probe) are located in the
   references, and those on the other side neither continue the
   reference across the match (continues_reference()) nor are found next
   to the probe. The other side is given CHIMERA_OUTER_PROBES chances,
   the probe next to the match and those after it, as the segment can
   differ there from the references (e.g. at the cleavage site of the
   HA, just before its Uni12-like site): a read which runs through a
   site of the segment must not be cut there.
*/
static bool is_discontinuous(chimera_finder_t *self, const char *seq,
    size_t len, const terminus_match_t *m) {
  long probe = (long)reference_set_probe_len(self->refs);
  long before = m->from, after = m->to + 1;
  /* (the first base of the probe before the match) */
  long first = before - probe > 0 ? before - probe : 0;
  reference_hit_t inner, outer;
  /* (the amplicon side must hold a whole probe: fewer bases, e.g. those
     between the primer of the start of the read and a match just after
     it, are located too easily) */
  if (m->start ? after + probe > (long)len : before < probe)
    return false;
  if (m->start)
    locate(self, seq, len, after, after + probe, &inner);
  else
    locate(self, seq, len, before - probe, before, &inner);
  if (!inner.mapped)
    return false;
  if (continues_reference(self, seq, len, m, &inner))
    return false;
  for (long i = 0; i < CHIMERA_OUTER_PROBES; i++) {
    /* (the probe of the other side, <i> probes away from the match) */
    long tolerance = (i + 1) * CHIMERA_CONTINUITY_TOLERANCE;
    bool continuous;
    if (m->start) {
      long from = before - (i + 1) * probe;
      locate(self, seq, len, from, from + probe, &outer);
      continuous = is_continuous(self->refs, &outer, &inner,
                                 after - (from > 0 ? from : 0), tolerance);
    } else {
      long from = after + i * probe;
      locate(self, seq, len, from, from + probe, &outer);
      continuous = is_continuous(self->refs, &inner, &outer, from - first,
                                 tolerance);
    }
    if (continuous)
      return false;
  }
  return true;
}

/* whether the end of an amplicon <end> and the start of one <start>
   after it can be a pair in a read of <len> bases (see chimera.h) */
static bool is_pair(const terminus_match_t *end,
    const terminus_match_t *start, size_t len) {
  return !end->start && start->start &&
         start->from - end->to - 1 <= CHIMERA_MAX_GAP &&
         end->n_errors + start->n_errors <= CHIMERA_MAX_PAIR_ERRORS &&
         /* (bases enough for an amplicon on each side) */
         end->from >= CHIMERA_MIN_PART &&
         (long)len - 1 - start->to >= CHIMERA_MIN_PART;
}

/* whether the read runs through the pair <end>, <start>: the bases
   before it and those after it are next to each other in a reference */
static bool runs_through(chimera_finder_t *self, const char *seq,
    size_t len, const terminus_match_t *end, const terminus_match_t *start) {
  long probe = (long)reference_set_probe_len(self->refs);
  long from = end->from - probe > 0 ? end->from - probe : 0;
  reference_hit_t a, b;
  locate(self, seq, len, from, end->from, &a);
  locate(self, seq, len, start->to + 1, start->to + 1 + probe, &b);
  return is_continuous(self->refs, &a, &b, start->to + 1 - from,
                       CHIMERA_OUTER_PROBES * CHIMERA_CONTINUITY_TOLERANCE);
}

/* end the current part at <to> and begin the next one at <from>; false
   if there is no room for another part */
static bool cut(chimera_part_t *parts, size_t *n, long to, long from) {
  if (*n + 1 >= CHIMERA_MAX_PARTS)
    return false;
  chimera_part_t *last = parts + *n - 1;
  /* (a part without any base, e.g. before a match at the start of the
     read, is not kept) */
  if (to < last->from)
    last->from = from;
  else {
    last->to = to;
    parts[(*n)++].from = from;
  }
  return true;
}

/* cut at the single match <m> if the read stops there: on the outer
   side of its primer */
static bool cut_single(chimera_finder_t *self, const char *seq, size_t len,
    const terminus_match_t *m, chimera_part_t *parts, size_t *n) {
  /* (not the primer of an end of the read) */
  bool inside = m->start ? m->from > self->window :
                m->to < (long)len - 1 - self->window;
  if (!inside || !is_discontinuous(self, seq, len, m))
    return true;
  long bound = terminus_matches_primer_bound(self->termini, seq, len, m);
  return m->start ? cut(parts, n, bound - 1, bound) :
         cut(parts, n, bound, bound + 1);
}

/* whether the single match <i> of <matches> (<n> of them) is left to
   the trimming of the 3' end of its amplicon: the next match outwards
   is of the same kind, a primer of the right end, has fewer errors and
   lies within the window. A site of the segment similar to a primer
   near the 3' end then does not cut the read, and the primer search of
   that end chooses between the two */
static bool better_three_prime_outside(const chimera_finder_t *self,
    const terminus_match_t *matches, size_t n, size_t i) {
  const terminus_match_t *m = matches + i;
  const terminus_match_t *o = m->start ? (i > 0 ? m - 1 : NULL) :
                              (i + 1 < n ? m + 1 : NULL);
  if (o == NULL || o->start != m->start || !o->right ||
      o->n_errors >= m->n_errors)
    return false;
  long gap = m->start ? m->from - o->to - 1 : o->from - m->to - 1;
  return gap <= self->window;
}

size_t chimera_finder_run(chimera_finder_t *self, const char *seq,
    size_t len, chimera_part_t *parts) {
  assert(self != NULL);
  assert(seq != NULL || len == 0);
  assert(parts != NULL);
  if (len == 0)
    return 0;
  terminus_match_t matches[TERMINUS_MATCHES_MAX];
  size_t n_matches = terminus_matches_find(self->termini, seq, len,
                                           matches);
  size_t n = 1;
  parts[0].from = 0;
  for (size_t i = 0; i < n_matches; i++) {
    const terminus_match_t *m = matches + i;
    bool ok = true;
    if (i + 1 < n_matches && is_pair(m, m + 1, len)) {
      /* a pair: the gap is dropped, unless the read runs through it
         (the two matches are then template) */
      if (self->refs == NULL || !runs_through(self, seq, len, m, m + 1))
        ok = cut(parts, &n, m->to, m[1].from);
      i++;
    } else if (self->refs != NULL &&
               !better_three_prime_outside(self, matches, n_matches, i)) {
      ok = cut_single(self, seq, len, m, parts, &n);
    }
    if (!ok)
      break;
  }
  parts[n - 1].to = (long)len - 1;
  if (parts[n - 1].to < parts[n - 1].from)
    n--;
  return n;
}
