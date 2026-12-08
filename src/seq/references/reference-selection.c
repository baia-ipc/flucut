/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "reference-index.h"
#include "reference-selection.h"

struct reference_selection_t {
  /* whether each record is used, and whether it is the one chosen for
     its segment */
  bool *allowed;
  bool *chosen;
  /* the votes of each record in the choice (NULL: none) */
  size_t *votes;
  /* the k-mers of the records used, and the record of each sequence of
     that index (<n_kept> of them) */
  kmer_index_t *kmers;
  uint32_t *kept;
  size_t n_kept;
};

reference_selection_t* reference_selection_new(const fasta_t *fasta,
    const bool *allowed, const bool *chosen, const size_t *votes) {
  if (allowed == NULL || fasta == NULL || fasta->n_records == 0)
    return NULL;
  size_t n = fasta->n_records;
  reference_selection_t *self;
  XMALLOC(self, sizeof(reference_selection_t));
  XMALLOC(self->allowed, sizeof(bool) * n);
  memcpy(self->allowed, allowed, sizeof(bool) * n);
  XCALLOC(self->chosen, n, sizeof(bool));
  if (chosen != NULL)
    memcpy(self->chosen, chosen, sizeof(bool) * n);
  self->votes = NULL;
  if (votes != NULL) {
    XMALLOC(self->votes, sizeof(size_t) * n);
    memcpy(self->votes, votes, sizeof(size_t) * n);
  }
  const char **seqs;
  size_t *lens;
  XMALLOC(seqs, sizeof(char *) * n);
  XMALLOC(lens, sizeof(size_t) * n);
  XMALLOC(self->kept, sizeof(uint32_t) * n);
  self->n_kept = 0;
  for (size_t i = 0; i < n; i++) {
    if (!allowed[i])
      continue;
    seqs[self->n_kept] = fasta->records[i].seq;
    lens[self->n_kept] = fasta->records[i].seq_len;
    self->kept[self->n_kept++] = (uint32_t)i;
  }
  self->kmers = kmer_index_new(seqs, lens, self->n_kept, REFERENCE_KMER_LEN);
  free(seqs);
  free(lens);
  return self;
}

const bool* reference_selection_allowed(const reference_selection_t *self) {
  return self == NULL ? NULL : self->allowed;
}

const bool* reference_selection_chosen(const reference_selection_t *self) {
  return self == NULL ? NULL : self->chosen;
}

const size_t* reference_selection_votes(const reference_selection_t *self) {
  return self == NULL ? NULL : self->votes;
}

const kmer_index_t* reference_selection_kmers(
    const reference_selection_t *self) {
  assert(self != NULL);
  return self->kmers;
}

uint32_t reference_selection_record(const reference_selection_t *self,
    uint32_t i) {
  assert(self != NULL);
  assert(i < self->n_kept);
  return self->kept[i];
}

void reference_selection_delete(reference_selection_t *self) {
  if (self == NULL)
    return;
  free(self->allowed);
  free(self->chosen);
  free(self->votes);
  kmer_index_delete(self->kmers);
  free(self->kept);
  free(self);
}
