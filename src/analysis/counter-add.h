/* (c) 2026 Giorgio Gonnella */

/*
   Counting the reads in a counter (counter.h): the analysis of each
   read, the reads written, cut or filtered out, and what the reads carry
   at the cleavage site and the markers.
*/

#ifndef COUNTER_ADD_H
#define COUNTER_ADD_H

#include "counter.h"

/*
   Count the analysis <a> of a read of length <len> (the reads written or
   too short are counted by counter_add_written() or
   counter_add_too_short())
*/
void counter_add_read(counter_t *self, const amplicon_t *a, size_t len);

/* The same, for a read already located on the references of the counter
   (<cover>, see read_cover_locate()) */
void counter_add_located_read(counter_t *self, const amplicon_t *a,
    size_t len, const read_cover_t *cover);

/*
   Count a read of length <len> split into <n_parts> parts (chimera.h),
   of <parts_len> bases together, each of which was counted by
   counter_add_read(): the reads and the bases of the input are counted
   once
*/
void counter_add_split(counter_t *self, size_t n_parts, size_t len,
    size_t parts_len);

/*
   Count a read of the input for the statistics of the reads: its <len>
   bases, with the qualities <qual> (NULL: none); <title>: its title, of
   length <title_len>, read for the metadata of the run (NULL: not read;
   the titles of some reads are enough, as those of a run say the same)
*/
void counter_add_input(counter_t *self, size_t len, const char *qual,
    const char *title, size_t title_len);

/* Count a read cut at the junction of its internal deletion (its flanks
   are counted by counter_add_written() or counter_add_too_short()) */
void counter_add_cut(counter_t *self);

/* Count a read cut at the junction which is also cut at a short deletion
   next to it (counted by counter_add_cut() too) */
void counter_add_cut_again(counter_t *self);

/* Count a read of the category <category> filtered out (not written) */
void counter_add_filtered(counter_t *self, size_t category);

/* Count a read written, with <len> bases, of the category <category>
   (READ_CATEGORY_*), with the qualities <qual> (NULL: none) */
void counter_add_written(counter_t *self, size_t len, size_t category,
    const char *qual);

/*
   Count a read the cleavage site of the haemagglutinin was looked for
   in, and the motif <nt> read from one (cleavage-counts.h); which reads
   are read is decided by the trimmer
*/
void counter_set_cleavage_reference(counter_t *self, const char *aa,
    const char *fusion);
void counter_add_cleavage_searched(counter_t *self);
void counter_add_cleavage(counter_t *self, const char *nt);
void counter_add_cleavage_control(counter_t *self, size_t i,
    const char *nt);
void counter_add_cleavage_fusion(counter_t *self, const char *nt);
void counter_add_cleavage_wide(counter_t *self, const char *nt);

/*
   Read the markers of <chosen> out of the <len> bases of <read> and
   count them (marker-read.h), with the anchors of its reference in
   <anchors>; <ref>: the reference the read was located on, negative
   where it was not; <breaks>: where the read does not follow its
   reference (marker-read.h)
*/
void counter_add_markers(counter_t *self, const marker_anchors_t *anchors,
    const marker_reference_t *const *chosen, long ref,
    const marker_breaks_t *breaks, const char *read, size_t len,
    double max_error_rate);

/*
   The reads of each HA and NA subtype among the first reads of the
   sample (subtype-reads.h): set once for a sample, from the reads its
   references were chosen from
*/
void counter_set_subtype_reads(counter_t *self,
    const subtype_reads_t *subtype_reads);

/* Count a sample which chose the references <chosen> for its segments
   (a value for each reference; NULL: none, see chosen-references.h) */
void counter_add_chosen_references(counter_t *self, const bool *chosen);

/* Count a read not written, as too short */
void counter_add_too_short(counter_t *self);

#endif
