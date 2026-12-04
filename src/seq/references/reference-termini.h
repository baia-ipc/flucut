/* (c) 2026 Giorgio Gonnella */

/*
   The template bounds of a reference: where its conserved termini are.

   The template of a complete amplicon begins after the conserved terminus
   of the 5' end of the segment (12 bases in influenza A, 9 in influenza
   B) and ends before the one of its 3' end (13 bases, or 10), as the
   primers are those termini. A reference record may hold its termini
   whole, in part, or not at all; the probe of a terminal end maps next
   to the terminus in the first case, at the first base of the record in
   the last. The terminal window (reference.h) is therefore measured from
   the template bounds of each reference, found here, and not from its
   first or last base.
*/

#ifndef REFERENCE_TERMINI_H
#define REFERENCE_TERMINI_H

#include <stddef.h>

/* the bases at each end of a reference searched for its terminus, and the
   errors allowed in it */
#define REFERENCE_TERMINI_REGION 20
#define REFERENCE_TERMINI_MAX_ERRORS 2

/*
   The first and the last base of the template of the reference <seq>
   (length <len>), 0-based: the base after the conserved terminus found
   within the first REFERENCE_TERMINI_REGION bases (with at most
   REFERENCE_TERMINI_MAX_ERRORS errors, which can be missing outer bases;
   the terminus of influenza A or B with fewer errors, the longer one if
   as many), else the first base of the record; the same at the end of
   the record
*/
void reference_termini_find(const char *seq, size_t len, long *first,
    long *last);

void reference_termini_test(void);

#endif
