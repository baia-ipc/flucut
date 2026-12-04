/* (c) 2026 Giorgio Gonnella */

/*
   Classification of a read against the reference segments, to tell a read
   which starts at the conserved terminus of a segment (a normal amplicon)
   from one which starts at an interior position of a segment (internal
   priming, see docs/manual/internal_priming.rst).

   The idea
   --------

   A read of a normal amplicon begins with the universal primer, and the
   sequence after the primer is the start of the segment: it aligns to the
   reference at the very beginning of the segment (the conserved terminus
   is the first bases of the segment).

   A read started at an internal site also begins with the primer, but the
   sequence after the primer is taken from the middle of the segment: it
   aligns to the reference at an interior position. The primer-derived
   bases at the 5' end of such a read are not the template there, and are
   the ones which carry the artefact into the consensus.

   So the sequence of the read after its 5' primer (a probe) is located in
   the references: if it maps near the start of a segment, the read is a
   normal amplicon; if it maps to an interior position, the read is
   internally primed, and the primer-derived prefix is trimmed (only that
   prefix: the rest of the read is genuine interior template and is kept,
   see trimmer).

   The classification decides the trimming only when the conserved
   termini are kept (TRIM_TERMINUS, see amplicon.h), which then requires
   the references; with the default trimming, which removes every
   primer, it measures internal priming for the report. The references
   are whole segments (or at least enough of each
   segment to contain both the terminal and the interior mapping
   positions); scripts/fetch_references.py downloads them.

   The same procedure runs against the references of all eight segments,
   which also tells, from the data, in which segments internal priming
   occurs (the artefact which motivated flucut is in HA; whether it occurs
   elsewhere is measured, not assumed).

   The references are indexed once (reference-index.h); a searcher
   (reference_set_t, below) locates the probes in them.
*/

#ifndef REFERENCE_H
#define REFERENCE_H

#include <stdbool.h>
#include <stddef.h>
#include "fasta.h"
#include "logger.h"
#include "reference-index.h"
#include "reference-selection.h"

/* a probe mapped to the references */
typedef struct {
  bool mapped;
  size_t ref_index;    /* the reference the probe mapped to */
  long ref_len;        /* its length */
  /* the probe mapped to the minus strand of the reference (its reverse
     complement mapped to the plus strand): the read runs from the end of
     the segment towards its start */
  bool reverse;
  /* the position in the reference (on its plus strand) of the first base
     of the probe, i.e. of the first base of the read after its 5' primer;
     for a reverse match, this is the last position of the alignment on
     the plus strand */
  long ref_start;
  long n_errors;
  /* another reference has a match with as few errors: the probe does not
     tell the two apart */
  bool ambiguous;
} reference_hit_t;

/* probes shorter than this are not located (too short to be placed
   reliably in a segment); reference_set_locate() then reports no hit */
#define REFERENCE_MIN_PROBE_LEN 16

/* default length of the probe */
#define REFERENCE_DEFAULT_PROBE_LEN 32

/* default fraction of the probe allowed to be errors (Nanopore reads) */
#define REFERENCE_DEFAULT_MAX_ERROR_RATE 0.2

/* default terminal window (see reference_set_terminus_distance()): an
   end is terminal if the template next to its primer begins within this
   many bases of the terminus of its reference. The probes of terminal
   ends fall within a few bases of it (errors at the read end move the
   alignment by one or two bases), while internal priming sites lie from
   about 20 bases inside the segment on */
#define REFERENCE_DEFAULT_TERMINAL_WINDOW 10

/* a searcher of probes in the references */
typedef struct reference_set_t reference_set_t;

/*
   Create a searcher for the indexed references <index> (which must exist
   as long as the searcher is used).

   <probe_len>: the number of bases after the 5' primer used to locate the
   read in the references; <max_error_rate>: the fraction of the probe
   allowed to be errors (the probe is matched with at most
   probe_len * max_error_rate errors).
*/
reference_set_t* reference_set_new(const reference_index_t *index,
    size_t probe_len, double max_error_rate);

/* Align each probe to every reference, without the index (slower; the
   result is the one the index approximates) */
void reference_set_set_exhaustive(reference_set_t *self, bool exhaustive);

/* Consider only the references of <selection> (which must exist as long
   as it is used, and can be shared by the sets of several threads);
   NULL (the default) considers all. Each read should be classified
   against the references of each segment which are closest to its
   sample (see auto_settings_choose_references()), as the other
   references of a segment, e.g. those of other subtypes, match it
   spuriously (their untranslated regions are conserved, their coding
   regions diverge). The seeded search uses the k-mer index of the
   selection, so that it costs in proportion to the references kept, not
   to the whole set. */
void reference_set_restrict(reference_set_t *self,
    const reference_selection_t *selection);

/* Consider only the references of the segment <segment> (1 to 8, from
   their FASTA descriptions, see segments.h); 0 (the default) considers
   all. For runs of one segment only (e.g. an HA amplicon): the probes
   are not compared to the other segments, which is faster and leaves no
   chance matches in them. It combines with reference_set_restrict() */
void reference_set_restrict_segment(reference_set_t *self, int segment);

/* Whether the reference <ref> is considered, given the restrictions to
   some references and to a segment */
bool reference_set_allows(const reference_set_t *self, size_t ref);

/* Search the probes by their k-mers only, without the exhaustive search
   of the probes they do not locate (see above) */
void reference_set_set_seeds_only(reference_set_t *self, bool seeds_only);

/*
   Locate <probe> (length <probe_len>; the start of the read after its 5'
   primer) in the references, on both strands; only the first
   min(<probe_len>, probe length of the set) bases are used, and a probe
   with fewer than REFERENCE_MIN_PROBE_LEN of them other than N is not
   located.

   The best match (fewest errors) is stored in <hit>. Among equally good
   matches, the one nearest to the terminus from which the read would
   start (the start of the segment for a forward match, its end for a
   reverse one) is chosen: an ambiguous read is classified as terminal,
   and thus kept intact. The searcher contains buffers: use one per
   thread.
*/
void reference_set_locate(reference_set_t *self, const char *probe,
    size_t probe_len, reference_hit_t *hit);

/*
   As reference_set_locate(), but always by the k-mers of the probe alone,
   whatever the settings of the searcher: a probe which shares no exact
   k-mer with a reference is not located. The cost does not depend on the
   number of references; for the probes whose location is only wanted if
   it is cheap (see placement.h).
*/
void reference_set_locate_seeded(reference_set_t *self, const char *probe,
    size_t probe_len, reference_hit_t *hit);

/*
   As reference_set_locate(), in the reference <ref_index> alone and on
   one strand: the plus strand, or (<reverse>) the minus strand. The
   probe is aligned to the whole reference, without the index: for a
   probe whose reference is known, e.g. from the other end of its read,
   which is thus located whenever it is there, also where the k-mers of
   a sample which differs from the reference do not find it. Among
   equally good matches, the one nearest to the terminus is chosen.
*/
void reference_set_locate_in(reference_set_t *self, const char *probe,
    size_t probe_len, size_t ref_index, bool reverse,
    reference_hit_t *hit);

/*
   As reference_set_locate_in(), among the alignments which lie between
   the positions <from> and <to> of the reference (0-based, inclusive;
   limited to the reference): for a probe which is of use only if it
   lies where it is expected.
*/
void reference_set_locate_within(reference_set_t *self, const char *probe,
    size_t probe_len, size_t ref_index, bool reverse, long from, long to,
    reference_hit_t *hit);

/*
   As reference_set_locate_within(), for a probe expected to begin at
   <at> (the position of its first base, as in reference_hit_t), give or
   take <slack> bases, with the errors <max_error_rate> instead of those
   of the set: a probe whose place is known from elsewhere (the other end
   of its read) needs only to be confirmed there, and the narrow window
   leaves little room for a chance match.
*/
void reference_set_locate_near(reference_set_t *self, const char *probe,
    size_t probe_len, size_t ref_index, bool reverse, long at, long slack,
    double max_error_rate, reference_hit_t *hit);

/*
   Whether the mapped probe <hit> is at a terminus of the segment (a
   normal amplicon) rather than at an interior position (internal
   priming): within <terminal_window> bases of the first base of the
   reference for a forward match, of its last base for a reverse match.
   For an end whose position is inferred from the length of a read,
   with a window to match (read-cover.c); the probe of an end with a
   primer is measured from the termini of its reference instead
   (reference_set_terminus_distance()). The hit must be mapped.
*/
bool reference_hit_is_terminal(const reference_hit_t *hit,
    long terminal_window);

/*
   The distance of the mapped probe <hit> from the terminus of the
   segment: the bases between the first base of the template of its
   reference and the first base of the probe for a forward match, or
   between the first base of the probe and the last base of the template
   for a reverse match (reference-termini.h); negative if the probe
   begins outside the template. Measured from the termini found in each
   reference, it does not depend on whether a reference holds its
   termini whole, in part or not at all.
*/
long reference_set_terminus_distance(const reference_set_t *self,
    const reference_hit_t *hit);

/* The first and the last base of the template of the reference <ref>
   (reference-termini.h) */
void reference_set_template_bounds(const reference_set_t *self, size_t ref,
    long *first, long *last);

/* The number of references */
size_t reference_set_size(const reference_set_t *self);

/* The probe length of the set */
size_t reference_set_probe_len(const reference_set_t *self);

/* The sequences of the references */
const fasta_t* reference_set_fasta(const reference_set_t *self);

/* The index of the references */
const reference_index_t* reference_set_index(const reference_set_t *self);

/* Delete (NULL is accepted) */
void reference_set_delete(reference_set_t *self);

#endif
