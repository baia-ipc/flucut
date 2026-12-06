/* (c) 2026 Giorgio Gonnella */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "kmer-index.h"
#include "reference-anchor.h"
#include "reference-index.h"
#include "sequtil.h"
#include "test.h"

/* a vote of a piece: the template starts at <start> of the reference
   <ref>, on its plus strand (or, if <reverse>, its minus strand) */
typedef struct {
  uint32_t ref;
  bool reverse;
  long start;
  long piece;
} vote_t;

struct reference_anchor_t {
  const reference_set_t *refs;
  kmer_index_hit_t *hits;
  size_t hits_cap;
  vote_t *votes;
  size_t votes_cap;
  char rc[REFERENCE_ANCHOR_PIECE + 1];
};

reference_anchor_t* reference_anchor_new(const reference_set_t *refs) {
  reference_anchor_t *self;
  XCALLOC(self, 1, sizeof (reference_anchor_t));
  self->refs = refs;
  return self;
}

void reference_anchor_delete(reference_anchor_t *self) {
  if (self == NULL)
    return;
  free(self->hits);
  free(self->votes);
  free(self);
}

static int compare_votes(const void *a, const void *b) {
  const vote_t *x = a, *y = b;
  if (x->ref != y->ref)
    return x->ref < y->ref ? -1 : 1;
  if (x->reverse != y->reverse)
    return x->reverse ? 1 : -1;
  if (x->start != y->start)
    return x->start < y->start ? -1 : 1;
  return x->piece < y->piece ? -1 : (x->piece > y->piece);
}

/* the votes of the piece <p> (at <offset> of the template) on one strand:
   <query> is the piece, or its reverse complement if <reverse>; returns
   the number of votes added */
static size_t add_votes(reference_anchor_t *self, const char *query,
    long piece, long offset, bool reverse, size_t n_votes) {
  const kmer_index_t *kmers =
      reference_index_kmers(reference_set_index(self->refs));
  size_t n = kmer_index_diagonals(kmers, query, REFERENCE_ANCHOR_PIECE,
                                  REFERENCE_MAX_KMER_OCC, &self->hits,
                                  &self->hits_cap);
  if (n > REFERENCE_ANCHOR_MAX_PLACES)
    return 0;
  XCHECKSPACEINC(self->votes, &self->votes_cap,
                 (n_votes + n) * sizeof (vote_t), 1024 * sizeof (vote_t));
  size_t added = 0;
  for (size_t i = 0; i < n; i++) {
    if (!reference_set_allows(self->refs, self->hits[i].seq))
      continue;
    /* forwards, the piece begins at the diagonal; on the minus strand,
       its last base is there, and its first base, as the template's,
       lies further on the plus strand */
    long d = self->hits[i].diagonal;
    long start = reverse ? d + REFERENCE_ANCHOR_PIECE - 1 + offset :
                           d - offset;
    /* the same start from neighbouring diagonals counts once */
    if (added > 0 && self->votes[n_votes + added - 1].ref ==
        self->hits[i].seq &&
        labs(self->votes[n_votes + added - 1].start - start) <= 1)
      continue;
    self->votes[n_votes + added] = (vote_t){.ref = self->hits[i].seq,
        .reverse = reverse, .start = start, .piece = piece};
    added++;
  }
  return added;
}

/* the number of distinct pieces among the votes <v>[0..<m>) (sorted, so
   that the pieces of one start are together) */
static long distinct_pieces(const vote_t *v, size_t m, bool *seen,
    long n_pieces) {
  memset(seen, 0, (size_t)n_pieces * sizeof (bool));
  long count = 0;
  for (size_t i = 0; i < m; i++)
    if (!seen[v[i].piece]) {
      seen[v[i].piece] = true;
      count++;
    }
  return count;
}

/* the location of the end of the template at <start> (or, if <at_end>,
   at its end), from the vote <v>, as a probe read from the end inwards */
static void end_hit(const reference_anchor_t *self, const vote_t *v,
    size_t n, bool at_end, reference_hit_t *hit) {
  const fasta_t *fa = reference_set_fasta(self->refs);
  long last = (long)n - 1;
  *hit = (reference_hit_t){.mapped = true, .ref_index = v->ref,
      .ref_len = (long)fa->records[v->ref].seq_len, .n_errors = -1,
      .ambiguous = false};
  if (!at_end) {
    hit->reverse = v->reverse;
    hit->ref_start = v->start;
  } else {
    hit->reverse = !v->reverse;
    hit->ref_start = v->reverse ? v->start - last : v->start + last;
  }
}

bool reference_anchor_find(reference_anchor_t *self, const char *seq,
    size_t n, reference_hit_t *start, reference_hit_t *end) {
  long n_pieces = (long)(n / REFERENCE_ANCHOR_PIECE);
  if (n_pieces < REFERENCE_ANCHOR_MIN_PIECES)
    return false;
  size_t m = 0;
  for (long p = 0; p < n_pieces; p++) {
    const char *piece = seq + p * REFERENCE_ANCHOR_PIECE;
    m += add_votes(self, piece, p, p * REFERENCE_ANCHOR_PIECE, false, m);
    reverse_complement(piece, REFERENCE_ANCHOR_PIECE, self->rc);
    m += add_votes(self, self->rc, p, p * REFERENCE_ANCHOR_PIECE, true, m);
  }
  if (m == 0)
    return false;
  qsort(self->votes, m, sizeof (vote_t), compare_votes);
  long band = REFERENCE_ANCHOR_BAND +
              (long)(REFERENCE_ANCHOR_BAND_SHARE * (double)n);
  bool *seen;
  XCALLOC(seen, (size_t)n_pieces, sizeof (bool));
  long best = 0;
  size_t best_i = 0, best_m = 0;
  for (size_t i = 0, j = 0; i < m; i++) {
    if (j < i)
      j = i;
    while (j < m && self->votes[j].ref == self->votes[i].ref &&
           self->votes[j].reverse == self->votes[i].reverse &&
           self->votes[j].start - self->votes[i].start <= band)
      j++;
    long count = distinct_pieces(self->votes + i, j - i, seen, n_pieces);
    if (count > best) {
      best = count;
      best_i = i;
      best_m = j - i;
    }
  }
  free(seen);
  if (best < REFERENCE_ANCHOR_MIN_PIECES ||
      (double)best < REFERENCE_ANCHOR_MIN_SHARE * (double)n_pieces)
    return false;
  /* the pieces nearest to each end give its place */
  const vote_t *first = self->votes + best_i, *last = first;
  for (size_t i = best_i; i < best_i + best_m; i++) {
    if (self->votes[i].piece < first->piece)
      first = self->votes + i;
    if (self->votes[i].piece > last->piece)
      last = self->votes + i;
  }
  end_hit(self, first, n, false, start);
  end_hit(self, last, n, true, end);
  return true;
}

/* a template of 300 bases from position 200 of a reference, one base in
   twelve changed, is anchored there, on either strand; a random one is
   not, nor one of 640 bases of which only four pieces, collinear, are of
   the reference (fewer than REFERENCE_ANCHOR_MIN_SHARE of its pieces) */
void reference_anchor_test(void) {
  enum { LEN = 1000, FROM = 200, N = 300, LONG = 640 };
  unsigned long state = 7;
  char ref[LEN + 1], template[N + 1], rc[N + 1];
  test_random_dna_seq(ref, LEN, &state);
  fasta_record_t record = {.name = NULL, .description = NULL, .seq = ref,
                           .seq_len = LEN};
  fasta_t fa = {.records = &record, .n_records = 1};
  reference_index_t *ix = reference_index_new(&fa);
  reference_set_t *rs = reference_set_new(ix, 32, 0.2);
  reference_anchor_t *anchor = reference_anchor_new(rs);
  memcpy(template, ref + FROM, N);
  template[N] = '\0';
  for (size_t i = 5; i < N; i += 12)
    template[i] = template[i] == 'A' ? 'C' : 'A';
  reference_hit_t start, end;
  test_assert(reference_anchor_find(anchor, template, N, &start, &end));
  test_assert(!start.reverse && end.reverse);
  test_eq_long(start.ref_start, FROM);
  test_eq_long(end.ref_start, FROM + N - 1);
  reverse_complement(template, N, rc);
  rc[N] = '\0';
  test_assert(reference_anchor_find(anchor, rc, N, &start, &end));
  test_assert(start.reverse && !end.reverse);
  test_eq_long(start.ref_start, FROM + N - 1);
  test_eq_long(end.ref_start, FROM);
  test_random_dna_seq(template, N, &state);
  test_assert(!reference_anchor_find(anchor, template, N, &start, &end));
  char few[LONG + 1];
  test_random_dna_seq(few, LONG, &state);
  for (size_t p = 0; p < 4; p++)
    memcpy(few + p * 5 * REFERENCE_ANCHOR_PIECE,
           ref + FROM + p * 5 * REFERENCE_ANCHOR_PIECE,
           REFERENCE_ANCHOR_PIECE);
  test_assert(!reference_anchor_find(anchor, few, LONG, &start, &end));
  reference_anchor_delete(anchor);
  reference_set_delete(rs);
  reference_index_delete(ix);
}
