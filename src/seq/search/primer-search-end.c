/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <limits.h>
#include <stdlib.h>
#include "edlib.h"
#include "alloc.h"
#include "numutils.h"
#include "primer-search-end.h"
#include "primer-search-state.h"
#include "primers.h"

/* the cost of a start of the alignment which is not allowed, in the
   search at an end (see primer_search_end()) */
#define NO_START (INT_MAX / 2)

/* the cost of a start of the alignment after <q> missing bases, from a
   cost array of primer_search_end() */
static int start_cost(const long *cost, size_t q, long max_cost) {
  return cost[q] < 0 || cost[q] > max_cost ? NO_START : (int)cost[q];
}

/*
   The position in the read of the primer base <pos>, from the
   operations <ops> (<n_ops>, in the order of the read, or in the
   opposite order if <backward>) of an alignment which begins with the
   primer base <qpos> at the read position <tpos> (<pos> is at least
   <qpos> and at most the position after the last aligned base); as in
   map_primer_positions(), a read base inserted before a primer base is
   counted before it
*/
static long map_position(const char *ops, size_t n_ops, bool backward,
    long qpos, long tpos, long pos) {
  for (size_t i = 0; i < n_ops; i++) {
    char op = backward ? ops[n_ops - 1 - i] : ops[i];
    if (op == EDLIB_EDOP_DELETE) {
      tpos++;
      continue;
    }
    if (qpos == pos)
      return tpos;
    qpos++;
    if (op != EDLIB_EDOP_INSERT)
      tpos++;
  }
  return tpos;
}

/*
   The errors of an alignment of trace_back() (its operations <ops>,
   <n_ops>, from the inner end of the primer of length <m>, read from
   the outer side) in the primer bases <lo> to <hi> - 1 (from the outer
   side): a mismatch, a primer base missing in the read, a read base
   inserted after one of them
*/
static long errors_between(const char *ops, size_t n_ops, size_t m,
    size_t lo, size_t hi) {
  long errors = 0;
  size_t q = m;
  for (size_t i = 0; i < n_ops && q > lo; i++) {
    if (ops[i] != EDLIB_EDOP_MATCH && q <= hi)
      errors++;
    if (ops[i] != EDLIB_EDOP_DELETE)
      q--;
  }
  return errors;
}

/*
   The path of the alignment ending with the read base <end> - 1 (see
   primer_search_end(): the primer <a> (length <m>) and the read <b>
   from the outer side, the matrix in self->dp, of width <w>), from its
   inner end, into self->ops; the preferred operation is a match, then
   the start of the alignment (fewer errors), then a mismatch, then a
   gap. Returns the number of operations; <out_q> and <out_j> are set to
   the first primer and read positions of the alignment, <out_cost> to
   the cost of its start.
*/
static size_t trace_back(primer_search_t *self, const char *a,
    const char *b, size_t m, size_t w, const long *skip_cost,
    const long *edge_cost, long max_cost, size_t end, size_t *out_q,
    size_t *out_j, int *out_cost) {
  const int *d = self->dp;
  size_t n_ops = 0, q = m, j = end;
  int cost;
  for (;;) {
    int v = d[q * w + j];
    const int *diag = q > 0 && j > 0 ? d + (q - 1) * w + j - 1 : NULL;
    bool eq = diag != NULL &&
              self->eq[(unsigned char)a[q - 1]][(unsigned char)b[j - 1]];
    if (eq && *diag == v) {
      self->ops[n_ops++] = EDLIB_EDOP_MATCH;
      q--;
      j--;
      continue;
    }
    cost = q == 0 ? 0 : start_cost(j == 0 ? edge_cost : skip_cost, q,
                                   max_cost);
    if (cost == v)
      break;
    if (diag != NULL && !eq && *diag + 1 == v) {
      self->ops[n_ops++] = EDLIB_EDOP_MISMATCH;
      q--;
      j--;
    } else if (q > 0 && d[(q - 1) * w + j] + 1 == v) {
      // a primer base deleted in the read
      self->ops[n_ops++] = EDLIB_EDOP_INSERT;
      q--;
    } else {
      // a read base inserted
      assert(j > 0 && d[q * w + j - 1] + 1 == v);
      self->ops[n_ops++] = EDLIB_EDOP_DELETE;
      j--;
    }
  }
  *out_q = q;
  *out_j = j;
  *out_cost = cost;
  return n_ops;
}

bool primer_search_end(primer_search_t *self, const primer_t *primer,
    const char *read, size_t read_len, bool left, const long *skip_cost,
    const long *edge_cost, long max_cost, primer_hit_t *hit) {
  assert(self != NULL);
  assert(primer != NULL);
  assert(primer->seq_len > 0);
  assert(read != NULL);
  assert(skip_cost != NULL && skip_cost[0] == 0);
  assert(edge_cost != NULL && edge_cost[0] == 0);
  assert(hit != NULL);
  size_t m = primer->seq_len, n = read_len;
  if (n == 0 || max_cost < 0) {
    not_found(hit);
    return false;
  }
  // the primer (a) and the read (b) from the outer side
  const char *a = primer->seq, *b = read;
  if (!left) {
    XCHECKSPACEINC(self->rev, &self->rev_cap, m + n, 256);
    for (size_t i = 0; i < m; i++)
      self->rev[i] = primer->seq[m - 1 - i];
    for (size_t i = 0; i < n; i++)
      self->rev[m + i] = read[n - 1 - i];
    a = self->rev;
    b = self->rev + m;
  }
  /*
     d[q * w + j]: the lowest cost of an alignment of the first q primer
     bases (from the outer side, some of them missing at a cost) ending
     with the read base j - 1; the read bases before the alignment are
     free
  */
  size_t w = n + 1;
  XCHECKSPACEINC(self->dp, &self->dp_cap, sizeof(int) * (m + 1) * w,
                 sizeof(int) * 4096);
  int *d = self->dp;
  for (size_t j = 0; j <= n; j++)
    d[j] = 0;
  for (size_t q = 1; q <= m; q++) {
    int *row = d + q * w, *up = row - w;
    const bool *eq = self->eq[(unsigned char)a[q - 1]];
    int v = start_cost(edge_cost, q, max_cost);
    row[0] = up[0] + 1 < v ? up[0] + 1 : v;
    int skip = start_cost(skip_cost, q, max_cost);
    for (size_t j = 1; j <= n; j++) {
      v = up[j - 1] + !eq[(unsigned char)b[j - 1]];
      if (up[j] + 1 < v)
        v = up[j] + 1;
      if (row[j - 1] + 1 < v)
        v = row[j - 1] + 1;
      if (skip < v)
        v = skip;
      row[j] = v;
    }
  }
  /*
     the end with the lowest cost; among equal ones, the outermost. Two
     ends of equal cost differ by read bases which the read alone cannot
     assign: the inner one takes them as primer, the outer one as
     template. The outer one is taken, so that in doubt a base of
     template is kept rather than removed: e.g. where the last primer
     base, G, meets a template G and the read has an error in the primer,
     an alignment ending one base further in costs the same, and would
     remove the template G (the price: a primer base with an error in
     the read, e.g. a substituted last base, is kept instead)
  */
  const int *last = d + m * w;
  size_t best = 0;
  for (size_t j = 1; j <= n; j++)
    if (last[j] <= max_cost && (best == 0 || last[j] < last[best]))
      best = j;
  if (best == 0) {
    not_found(hit);
    return false;
  }
  XCHECKSPACEINC(self->ops, &self->ops_cap, m + n, 256);
  size_t q, j;
  int cost;
  size_t n_ops = trace_back(self, a, b, m, w, skip_cost, edge_cost,
                            max_cost, best, &q, &j, &cost);
  /* the alignment: primer bases q to m - 1 (from the outer side) with
     the read bases j to best - 1 (from the outer side) */
  bool edge = j == 0 && q > 0;
  hit->partial = edge;
  hit->n_errors = last[best] - cost;
  size_t ta = primer->terminus_from, tb = ta + primer->terminus_len;
  hit->terminus_errors = left ?
      errors_between(self->ops, n_ops, m, ta, tb) :
      errors_between(self->ops, n_ops, m, m - tb, m - ta);
  long skipped = (long)q, len = (long)n;
  long pa = (long)primer->terminus_from,
       pb = (long)(primer->terminus_from + primer->terminus_len);
  if (left) {
    hit->start = (long)j;
    hit->end = (long)best - 1;
    // the operations are in the opposite order of the read
    hit->terminus_start = pa < skipped ?
        (edge ? pa - skipped : hit->start) :
        map_position(self->ops, n_ops, true, skipped, hit->start, pa);
    hit->terminus_end = pb < skipped ?
        (edge ? pb - skipped : hit->start) :
        map_position(self->ops, n_ops, true, skipped, hit->start, pb);
  } else {
    hit->start = len - (long)best;
    hit->end = len - 1 - (long)j;
    // the last aligned primer base is m - 1 - skipped
    long after = (long)m - skipped;
    hit->terminus_start = pa > after ?
        (edge ? hit->end + 1 + pa - after : hit->end + 1) :
        map_position(self->ops, n_ops, false, 0, hit->start, pa);
    hit->terminus_end = pb > after ?
        (edge ? hit->end + 1 + pb - after : hit->end + 1) :
        map_position(self->ops, n_ops, false, 0, hit->start, pb);
  }
  return true;
}

