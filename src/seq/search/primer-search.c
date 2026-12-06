/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "edlib.h"
#include "edlib-iupac.h"
#include "alloc.h"
#include "numutils.h"
#include "primer-search-state.h"
#include "primer-search.h"
#include "primers.h"

/* the character the read is padded with, to allow a primer to overhang
   it; it matches any base (it is the IUPAC code for "any base") */
#define PAD_CHAR 'N'

primer_search_t* primer_search_new(void) {
  primer_search_t *self;
  XMALLOC(self, sizeof(primer_search_t));
  self->padded = NULL;
  self->padded_cap = 0;
  memset(self->eq, 0, sizeof(self->eq));
  for (int c = 0; c < 256; c++)
    self->eq[c][c] = true;
  for (size_t i = 0; i < n_iupac_equalities; i++) {
    unsigned char a = (unsigned char)iupac_equalities[i].first,
                  b = (unsigned char)iupac_equalities[i].second;
    self->eq[a][b] = true;
    self->eq[b][a] = true;
  }
  self->dp = NULL;
  self->dp_cap = 0;
  self->rev = NULL;
  self->rev_cap = 0;
  self->ops = NULL;
  self->ops_cap = 0;
  return self;
}

void primer_search_delete(primer_search_t *self) {
  if (self == NULL)
    return;
  free(self->padded);
  free(self->dp);
  free(self->rev);
  free(self->ops);
  free(self);
}

/* edit distance between the primer and target[start..end] */
static long distance(const char *primer, size_t primer_len,
    const char *target, long start, long end) {
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  EdlibAlignResult result = edlibAlign(primer, (int)primer_len,
      target + start, (int)(end - start + 1),
      edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE,
                          pairs, n_pairs));
  assert(result.status == EDLIB_STATUS_OK);
  long d = result.editDistance;
  edlibFreeAlignResult(result);
  return d;
}

/*
   Positions in <target> of the bases of the primer at positions
   <pos_a> <= <pos_b>, for the alignment of the whole primer to
   target[start..end] (the alignment path is computed only for a primer
   which was found).

   A primer base aligned to a base of the target gives its position; a
   primer base which is deleted in the target gives the position of the
   target base which follows the deletion. The errors of the alignment
   in the primer bases <pos_a> to <pos_b> - 1 (a read base inserted
   after one of them counts) are stored in <out_errors>.

   The operations of the alignment path of edlib consume, in the
   orientation used here (the primer is the query, the read the target):
   EDLIB_EDOP_MATCH and EDLIB_EDOP_MISMATCH a base of each,
   EDLIB_EDOP_INSERT a base of the primer only, EDLIB_EDOP_DELETE a base
   of the read only (the names are those of edlib, which calls an
   insertion what is seen as a deletion from the read; the unit tests
   below check the resulting positions on reads with an insertion and
   with a deletion).
*/
static void map_primer_positions(const char *primer, size_t primer_len,
    const char *target, long start, long end, size_t pos_a, size_t pos_b,
    long *out_a, long *out_b, long *out_errors) {
  assert(pos_a <= pos_b);
  assert(pos_b <= primer_len);
  *out_a = start;
  *out_b = end + 1;
  *out_errors = 0;
  if (pos_a == 0 && pos_b == 0)
    return;
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  EdlibAlignResult result = edlibAlign(primer, (int)primer_len,
      target + start, (int)(end - start + 1),
      edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH,
                          pairs, n_pairs));
  assert(result.status == EDLIB_STATUS_OK);
  long qpos = 0, tpos = start;
  bool got_a = pos_a == 0, got_b = false;
  for (int i = 0; i < result.alignmentLength && !got_b; i++) {
    /* a base of the read inserted at a sought position belongs to the
       part of the primer before it (it is consumed before the position
       is reached): an inserted base at the end of the tail is tail, and
       is thus removed, rather than kept as a base of the terminus */
    if (result.alignment[i] == EDLIB_EDOP_DELETE) {
      if ((size_t)qpos > pos_a && (size_t)qpos <= pos_b)
        (*out_errors)++;
      tpos++;
      continue;
    }
    if (!got_a && (size_t)qpos == pos_a) {
      *out_a = tpos;
      got_a = true;
    }
    if ((size_t)qpos == pos_b) {
      *out_b = tpos;
      got_b = true;
      break;
    }
    /* a mismatch, or a base of the primer missing in the read, in the
       part sought */
    if (got_a && result.alignment[i] != EDLIB_EDOP_MATCH)
      (*out_errors)++;
    switch (result.alignment[i]) {
      case EDLIB_EDOP_MATCH:
      case EDLIB_EDOP_MISMATCH:
        qpos++;
        tpos++;
        break;
      case EDLIB_EDOP_INSERT:    /* a base of the primer, not of the read */
        qpos++;
        break;
      default:
        assert(false);
    }
  }
  /* a position at the end of the primer is reached after the last
     operation */
  if (!got_a && (size_t)qpos == pos_a)
    *out_a = tpos;
  if (!got_b && (size_t)qpos == pos_b)
    *out_b = tpos;
  edlibFreeAlignResult(result);
}

/*
   Search the primer in <target> (the read, of length <read_len>, padded
   by <pad_left> characters on the left and <target_len> - <read_len> -
   <pad_left> on the right); returns false if not found; otherwise the
   positions in the read (clipped to the read), whether the primer
   overhangs the read, the number of errors and the number of primer
   positions inside the read (in <in_read>, unless NULL)
*/
static bool search(const char *primer, size_t primer_len,
    size_t terminus_from, size_t terminus_len, const char *target,
    size_t target_len, long pad_left, long read_len, long max_errors,
    primer_hit_t *hit, long *in_read) {
  if (target_len == 0)
    return false;
  int n_pairs;
  const EdlibEqualityPair *pairs = edlib_iupac_equalities(&n_pairs);
  EdlibAlignResult result = edlibAlign(primer, (int)primer_len,
      target, (int)target_len,
      edlibNewAlignConfig((int)max_errors, EDLIB_MODE_HW, EDLIB_TASK_LOC,
                          pairs, n_pairs));
  assert(result.status == EDLIB_STATUS_OK);
  long n_errors = result.editDistance;
  if (n_errors < 0) {
    edlibFreeAlignResult(result);
    return false;
  }
  /* among equally good locations, prefer the (first) longest one */
  long start = result.startLocations[0], end = result.endLocations[0];
  for (int i = 1; i < result.numLocations; i++)
    if (result.endLocations[i] - result.startLocations[i] > end - start) {
      start = result.startLocations[i];
      end = result.endLocations[i];
    }
  edlibFreeAlignResult(result);
  /* extend the aligned region while the edit distance does not increase */
  while (start > 0 &&
         distance(primer, primer_len, target, start - 1, end) <= n_errors)
    start--;
  while (end < (long)target_len - 1 &&
         distance(primer, primer_len, target, start, end + 1) <= n_errors)
    end++;
  /* the bounds of the conserved terminus, before clipping the alignment
     to the read */
  long terminus_start, terminus_end, terminus_errors;
  map_primer_positions(primer, primer_len, target, start, end,
                       terminus_from, terminus_from + terminus_len,
                       &terminus_start, &terminus_end, &terminus_errors);
  hit->partial = start < pad_left || end >= pad_left + read_len;
  start -= pad_left;
  end -= pad_left;
  long clipped_start = start > 0 ? start : 0;
  long clipped_end = end < read_len - 1 ? end : read_len - 1;
  if (in_read != NULL)
    *in_read = clipped_end - clipped_start + 1;
  hit->start = clipped_start;
  hit->end = clipped_end;
  hit->n_errors = n_errors;
  hit->terminus_start = terminus_start - pad_left;
  hit->terminus_end = terminus_end - pad_left;
  hit->terminus_errors = terminus_errors;
  return true;
}

/* the search of a sequence whose last <terminus_len> bases are the
   conserved terminus (0: none) */
static bool run(primer_search_t *self, const char *seq, size_t seq_len,
    size_t terminus_from, size_t terminus_len, const char *read,
    size_t read_len, long max_errors, bool partial_left,
    bool partial_right, primer_hit_t *hit) {
  assert(self != NULL);
  assert(seq != NULL);
  assert(seq_len > 0);
  assert(terminus_from + terminus_len <= seq_len);
  assert(read != NULL);
  assert(hit != NULL);
  /* (unpadded: the whole alignment is in the read, in_read not needed) */
  if (search(seq, seq_len, terminus_from, terminus_len, read, read_len, 0,
             (long)read_len, max_errors, hit, NULL))
    return true;
  if (!partial_left && !partial_right) {
    not_found(hit);
    return false;
  }
  size_t max_overhang = seq_len / 2;
  size_t pad_left = partial_left ? max_overhang : 0;
  size_t pad_right = partial_right ? max_overhang : 0;
  size_t padded_len = pad_left + read_len + pad_right;
  XCHECKSPACEINC(self->padded, &self->padded_cap, padded_len + 1, 1024);
  memset(self->padded, PAD_CHAR, pad_left);
  memcpy(self->padded + pad_left, read, read_len);
  memset(self->padded + pad_left + read_len, PAD_CHAR, pad_right);
  self->padded[padded_len] = '\0';
  long in_read;
  if (!search(seq, seq_len, terminus_from, terminus_len, self->padded,
              padded_len, (long)pad_left, (long)read_len, max_errors, hit,
              &in_read) ||
      hit->n_errors > floordiv(max_errors * in_read, (long)seq_len)) {
    not_found(hit);
    return false;
  }
  return true;
}

bool primer_search_run(primer_search_t *self, const primer_t *primer,
    const char *read, size_t read_len, long max_errors, bool partial_left,
    bool partial_right, primer_hit_t *hit) {
  assert(primer != NULL);
  return run(self, primer->seq, primer->seq_len, primer->terminus_from,
             primer->terminus_len, read, read_len, max_errors,
             partial_left, partial_right, hit);
}

bool primer_search_run_seq(primer_search_t *self, const char *seq,
    size_t seq_len, const char *read, size_t read_len, long max_errors,
    bool partial_left, bool partial_right, primer_hit_t *hit) {
  /* no terminus: the whole alignment is tail (see primer-search.h) */
  return run(self, seq, seq_len, seq_len, 0, read, read_len, max_errors,
             partial_left, partial_right, hit);
}
