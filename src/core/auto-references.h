/* (c) 2026 Giorgio Gonnella */

/*
   The choice of the reference of each segment, and of the types of
   influenza, for a group of reads (see below). The decision from the
   votes is in reference-decision.h.
*/

#ifndef AUTO_REFERENCES_H
#define AUTO_REFERENCES_H

#include "logger.h"
#include "reference-decision.h"
#include "subtype-reads.h"
#include "trimmer.h"
#include "virus.h"

/* the reads used at first, and in all if a segment has too few votes in
   them; the probes taken from each read (see
   auto_settings_choose_references) */
#define AUTO_REFERENCE_READS 2000
#define AUTO_REFERENCE_MORE_READS 20000
#define AUTO_REFERENCE_PROBES 8
/* the share of the votes a type must have for the sample to be taken
   for that type alone (see auto_settings_choose_references) */
#define AUTO_VIRUS_SHARE 0.9

/*
   Choose, for each segment, the reference closest to the reads of
   <file>, among the references of that segment (e.g. those of several
   subtypes). Each group (a barcode, a different sample) is then
   classified against the chosen references only, so that the other
   references of a segment do not match it spuriously. Each segment is
   chosen by its own reads, as the segments of a virus can be closest
   to references of different subtypes (a reassortant); a segment whose
   reads do not single out a reference follows the clear ones.

   Probes are taken along the first AUTO_REFERENCE_READS reads
   (AUTO_REFERENCE_PROBES from each, evenly spaced) and located by their
   k-mers; a probe votes for the reference it is located in, unless
   another reference matches it as well (it then tells nothing).

   In the HA and the NA the votes of the references of a subtype are
   counted together, and the reference with most votes of the subtype
   with most votes leads; in the other segments, whose sequence does not
   follow the subtype of the isolate, the reference with most votes
   leads. A segment is clear if its leader has at least
   AUTO_REFERENCE_MIN_VOTES votes and at least AUTO_REFERENCE_MIN_SHARE
   of the votes of the segment: that reference is chosen. The other
   segments, except the HA and the NA, follow the clear ones, where they
   can: the subtype chosen
   in most clear segments (in case of a tie, the one with most votes in
   them) is the common subtype, and its reference is chosen
   - in a segment with too few votes;
   - in a segment without a clear lead, if it is a close contender (at
     least AUTO_REFERENCE_CLOSE_SHARE of the votes of the leading
     reference).
   The HA and the NA never follow: they make the subtype, which the
   other segments do not tell (the internal genes of a reassortant are
   often closest to references of another subtype).
   Where this does not apply (the HA and the NA, no clear segment,
   references without a subtype, the reference of the common subtype is
   not close), a
   segment without a clear lead takes its reference with most votes
   (the sample is about as close to other references, and more reads
   would not change that), and for a segment with too few votes the
   reads up to AUTO_REFERENCE_MORE_READS are used as well; if it still
   has too few, it keeps all its references.

   The references as close to the reads as the chosen one are kept
   with it: those with at least AUTO_REFERENCE_CLOSE_SHARE of its votes
   (in the HA and the NA, of its subtype); where a segment with too few
   votes follows the common subtype, all the references of that
   subtype; where a reference was chosen, at most
   AUTO_REFERENCE_MAX_KEPT per segment: the chosen one and those with
   most votes. A sample far from every reference of a segment splits its
   votes among several of them, each close to the reads in other
   places, and its probes are placed on any of them. The choices are
   reported.

   <kmers_only>, unless NULL, is set to whether the read ends of the
   sample are to be located by their k-mers only, without aligning the
   end of a read to the whole of each reference when no k-mer locates it
   (see auto_settings_kmers_only(): fewer than
   AUTO_REFERENCE_MIN_LOCATED of the probes were located; not with
   --exhaustive-search). In a sample which is mostly not influenza, that
   alignment finds almost nothing and takes most of the time.

   <types>, unless NULL, is set to the types of influenza of the sample:
   the type of the references most probes were located in, where it has
   at least AUTO_VIRUS_SHARE of the votes, and both types otherwise.
   The reads are then trimmed with the primers of those types alone
   (see amplicon_analyzer_restrict_virus).

   <subtype_reads>, unless NULL, is set to the reads of each HA and NA
   subtype among the reads used (subtype-reads.h), as those of one
   sample.

   <chosen>, unless NULL, is set to a new array (to be freed by the
   caller; NULL where NULL is returned) with a value for each reference:
   whether it is the reference chosen for its segment. Of the references
   kept for a segment, that one is the reference of the segment in the
   reports: its row, the reference residues of its markers and of the
   cleavage site. <votes>, if not NULL, is set to a new array (to be
   freed by the caller; NULL where NULL is returned) with the votes of
   each reference.

   Returns a new array with a value for each reference (whether it is
   considered, see reference_set_restrict), to be freed by the caller,
   or NULL if all references are considered (no segment has several
   references, or none was decided).
*/
bool* auto_settings_choose_references(const trimmer_config_t *config,
    const char *file, virus_set_t *types, subtype_reads_t *subtype_reads,
    bool **chosen, size_t **votes, bool *kmers_only, Logger *logger);

/*
   The types of influenza of the references <allowed> (all of them if
   <allowed> is NULL, see auto_settings_choose_references()), read from
   their descriptions: the type of a sample, where the references
   chosen for it are all of one type. Its reads are then analyzed with
   the primers of that type alone (see
   amplicon_analyzer_restrict_virus). Both types where the references
   are of both or where there are none.
*/
virus_set_t auto_settings_reference_types(const trimmer_config_t *config,
    const bool *allowed);


#endif
