/* (c) 2026 Giorgio Gonnella */

/*
   The decision of the reference of each segment from the votes of the
   probes of the reads (see auto-references.h): the votes of the
   references of a segment, the clear lead of one of them, the common
   subtype of the clear segments. The functions work on arrays with a
   value for each reference, without reads.
*/

#ifndef REFERENCE_DECISION_H
#define REFERENCE_DECISION_H

#include <stdbool.h>
#include <stddef.h>

/* the fewest votes of the reference chosen for a segment; its share of
   the votes of its segment from which its lead is clear; the share of
   the votes of the leading reference from which another one is a close
   contender */
#define AUTO_REFERENCE_MIN_VOTES 20
#define AUTO_REFERENCE_MIN_SHARE 0.6
/* (on simulated reads of 17 genomes outside the built-in set, the three
   values above change the share of read ends classified correctly by
   less than a point: above a close share of 0.25 the reference of the
   common subtype and the leading one are equally good, below it the
   first is worse; benchmark/reference_choice/) */
#define AUTO_REFERENCE_CLOSE_SHARE 0.5
/* the most references kept for a segment: the chosen one and those
   with most votes among the close ones; a sample far from every
   reference of a segment would otherwise keep many of them, and every
   read end is searched in all the references kept */
#define AUTO_REFERENCE_MAX_KEPT 6
/* the fewest probes tried, and the smallest share of them located by
   their k-mers, for the read ends of a sample to be searched in the
   whole references as well as by their k-mers (see
   auto_settings_kmers_only) */
#define AUTO_REFERENCE_MIN_PROBES 1000
#define AUTO_REFERENCE_MIN_LOCATED 0.2
/* the segments which make the subtype (HA, NA): their reference is never
   chosen after the other segments */
#define AUTO_REFERENCE_HA 4
#define AUTO_REFERENCE_NA 6

/* The reference with most votes among the <n> references of the segment
   <s> (of references with as many votes, the first), SIZE_MAX if the
   segment has none; their number and their votes are stored in
   <n_refs> and <total> */
size_t reference_segment_best(const int *segment, const size_t *votes,
    size_t n, int s, size_t *n_refs, size_t *total);

/* The choice in the segment <s>: the reference with most votes of the
   subtype with most votes (in the HA and the NA), or the reference with
   most votes (in the other segments). <lead> and <lead_votes> take the
   subtype and its votes (the reference's own votes where there is no
   subtype), <total> the votes of the segment and <clear> whether the
   lead is clear. SIZE_MAX if the segment has fewer than two
   references. */
size_t reference_segment_choice(const int *segment, const int *subtype,
    const size_t *votes, size_t n, int s, int *lead, size_t *lead_votes,
    size_t *total, bool *clear);

/*
   The decision of auto_settings_choose_references(), from the votes:
   <segment>, <subtype> and <votes> have a value for each of the <n>
   references (<subtype> is an id, -1 if not known; NULL if none is
   known); <allowed> is set for each. Returns the number of segments
   with several references and too few votes for a choice.
*/
size_t auto_settings_decide_references(const int *segment,
    const int *subtype, const size_t *votes, size_t n, bool *allowed);

/* The same, and <chosen> (NULL: not wanted) set for each reference:
   whether it is the one chosen for its segment (none in a segment with
   one reference or without a choice) */
size_t auto_settings_decide_chosen(const int *segment, const int *subtype,
    const size_t *votes, size_t n, bool *allowed, bool *chosen);

/*
   The common subtype of the clear segments (see
   auto_settings_choose_references()), -1 if there is none
*/
int auto_settings_common_subtype(const int *segment, const int *subtype,
    const size_t *votes, size_t n);

/* Whether the read ends of a sample are to be located by their k-mers
   only: of <tried> probes of its first reads (at least
   AUTO_REFERENCE_MIN_PROBES), fewer than AUTO_REFERENCE_MIN_LOCATED of
   them were <located> by their k-mers. The sample is then mostly not
   influenza (or very far from every reference), and aligning the end of
   each of its reads to the whole of every reference would find almost
   nothing, at the cost of most of the run time. */
bool auto_settings_kmers_only(size_t tried, size_t located);

/* Whether a reference with <ref_votes> is as close to the reads of a
   sample as the reference chosen for its segment, with <chosen_votes>:
   it has at least AUTO_REFERENCE_CLOSE_SHARE of its votes. Such
   references are kept with the chosen one (see
   auto_settings_choose_references) */
bool auto_settings_close(size_t ref_votes, size_t chosen_votes);

/* Whether a reference with <best_votes> of the <segment_votes> votes of
   its segment has a clear lead */
bool auto_settings_clear_lead(size_t best_votes, size_t segment_votes);

#endif
