/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stddef.h>
#include "fasta.h"
#include "reference.h"
#include "reference-index.h"
#include "reference-segment.h"

/* whether the reference <ref> has both its conserved termini */
static bool has_termini(const reference_set_t *self, size_t ref) {
  long first, last;
  reference_set_template_bounds(self, ref, &first, &last);
  return first > 0 &&
         last < (long)reference_set_fasta(self)->records[ref].seq_len - 1;
}

bool reference_set_same_segment(const reference_set_t *self, size_t ref,
    size_t other) {
  if (other == ref)
    return true;
  const reference_index_t *index = reference_set_index(self);
  int segment = reference_index_segment(index, ref),
      subtype = reference_index_subtype(index, ref);
  return segment > 0 && reference_index_segment(index, other) == segment &&
         subtype >= 0 && reference_index_subtype(index, other) == subtype &&
         has_termini(self, ref) && has_termini(self, other);
}

long reference_set_position_in(const reference_set_t *self,
    const reference_hit_t *hit, size_t ref) {
  long first, last, ref_first, ref_last;
  reference_set_template_bounds(self, hit->ref_index, &first, &last);
  reference_set_template_bounds(self, ref, &ref_first, &ref_last);
  return hit->reverse ? ref_last - (last - hit->ref_start) :
                        ref_first + (hit->ref_start - first);
}
