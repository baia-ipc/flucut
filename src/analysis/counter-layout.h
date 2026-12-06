/* (c) 2026 Giorgio Gonnella */

/*
   What a counter holds (counter.h), for the modules which work on its
   fields: counter.c (creation, merge, access), counter-add.c (counting
   the reads) and counter-save.c (saving and loading the counts).
   Nothing else includes this file.
*/

#ifndef COUNTER_LAYOUT_H
#define COUNTER_LAYOUT_H

#include <assert.h>
#include "alloc.h"
#include "counter.h"
#include "marker-read.h"

struct counter_t {
  counter_reads_t reads;
  /* reads by primer found, for each end */
  size_t n_variants[COUNTER_N_ENDS];
  size_t *variants[COUNTER_N_ENDS];
  /* internal ends: for each reference, NULL or the counts by primer
     (site_slot()) and position (slot * length + position) */
  const fasta_t *refs;
  size_t **sites;
  /* reconstructed coverage: for each reference, NULL or an array of
     2 * COVER_N_CATEGORIES * (seq_len + 1) counts; the start counts
     (side 0) and the end counts (side 1, the position after the span) of
     each category, prefix-summed by counter_coverage() */
  size_t **cover;
  lengths_t *lengths;
  read_stats_t *stats;
  read_metadata_t metadata;
  /* the cleavage site of the haemagglutinin read from the reads */
  cleavage_counts_t cleavage;
  /* the markers read from the reads (markers.h) */
  marker_counts_t markers;
  /* the reads of each HA and NA subtype among the first reads */
  subtype_reads_t subtype_reads;
  /* the reference chosen for each segment, of the samples counted */
  chosen_references_t chosen;
};

/* the index in cover[r] of the start (side 0) or end (side 1) count of
   category <cat> at position <pos>, for a reference of length <len> */
#define COVER_SLOTS(len) (COVER_N_CATEGORIES * ((len) + 1))
#define COVER_IDX(side, cat, pos, len) \
  ((side) * COVER_SLOTS(len) + (cat) * ((len) + 1) + (pos))

/* the primers which prime a site of the end <end>: its own, and for the
   right end the primers of the left end facing the layout (numbered
   after its own) */
static inline size_t n_site_primers(const counter_t *self, size_t end) {
  return self->n_variants[end] +
         (end == COUNTER_RIGHT ? self->n_variants[COUNTER_LEFT] : 0);
}

/* the number of site primers of all ends */
static inline size_t n_site_slots(const counter_t *self) {
  return n_site_primers(self, COUNTER_LEFT) +
         n_site_primers(self, COUNTER_RIGHT);
}

/* the slot of the counts of the site primer <k> of the end <end> */
static inline size_t site_slot(const counter_t *self, size_t end, size_t k) {
  assert(k < n_site_primers(self, end));
  return end == COUNTER_LEFT ? k : self->n_variants[COUNTER_LEFT] + k;
}

/* the counts of the sites of the reference <r> (allocated at its first
   site) */
static inline size_t* ref_sites(counter_t *self, size_t r) {
  if (self->sites[r] == NULL)
    XCALLOC(self->sites[r],
            n_site_slots(self) * self->refs->records[r].seq_len,
            sizeof(size_t));
  return self->sites[r];
}

/* the coverage counts of the reference <r> (allocated at its first read) */
static inline size_t* ref_cover(counter_t *self, size_t r) {
  if (self->cover[r] == NULL)
    XCALLOC(self->cover[r], 2 * COVER_SLOTS(self->refs->records[r].seq_len),
            sizeof(size_t));
  return self->cover[r];
}

#endif
