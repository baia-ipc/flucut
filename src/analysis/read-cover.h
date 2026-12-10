/* (c) 2026 Giorgio Gonnella */

/*
   Where a read lies on its reference, and its category.

   The span of a read on a reference is [start, start + template length)
   on the plus strand, anchored at whichever end mapped (see amplicon.h:
   the mapped probe positions and the kept length), or else where the
   read was placed by a probe from inside it (placement.h). This is an
   overview from the classification, not a base-by-base mapping: it
   ignores indels.

   The probe of an end begins after its primer, so the span is the
   template between the primers. The depth of the coverage counts the
   bases of the written read: where the conserved terminus of a terminal
   end is kept in it (TRIM_TERMINUS, amplicon.h), the depth span
   (read_cover_t.depth_from, depth_to) is the span widened by the bases of
   the terminus kept, so that the depth of a read reaches the end of its
   segment where the read reaches it. The category, the markers and the
   test of an internal deletion use the span between the probes.

   A complete amplicon (a primer at both ends) none of whose probes
   mapped is not placed on a segment: nothing in the references says
   which segment it belongs to. Its length may still be that of a
   segment (within 80 bases of that of a reference, and not as near to a
   reference of another segment); that alone does not establish the
   segment, so such a read is counted apart
   (READ_CATEGORY_UNPLACED_AMPLICON) and draws no depth anywhere.

   The ends of a read are those of its amplicon (amplicon.h): the 5'
   (left) end is the Uni12 side, the 3' (right) end the Uni13 side, in
   the orientation of the segment as the references hold it. In a read
   of the minus strand the 5' end of the amplicon is the end of the read.

   The class of a read (COVER_*) is the origin of its 5' end and its
   strand, unless its 3' end was internally primed: a primer was found
   at the 3' end, its probe mapped, and not at a terminus
   (ORIGIN_INTERNAL, with the terminal window and the rule for ambiguous
   hits of the 5' end, see reference.h). The primer is that of the right
   end of the scheme (Uni13), or a primer of the left end (Uni12) facing
   the layout there, where it annealed to the other strand
   (amplicon_t.facing). The position where the read ends is not
   evidence: a read which ends inside a segment without a primer there
   is a broken molecule, and a 3' end whose probe did not map stays of
   unknown origin. A read with both ends mapped much
   farther apart than its template length has an internal deletion
   (COVER_DELETION): it covers only its two flanks, up to its junction
   (junction.h), or, if the junction was not located, half of the
   template at each mapped end.

   The classes are those of the coverage plot of the report
   (counter_coverage()). The category of a read (READ_CATEGORY_*) merges
   them into the seven kinds of reads told apart in the output: the tag
   ct of the records, and the files of the --by-category option (see
   trimmer.h). One read has one category, the first that applies:

     unplaced_amplicon, unplaced_fragment
                  nothing in the references places the read
     deletion     both ends on one segment, much farther apart than the
                  template between them is long
     internal_5p  the 5' end internally primed (whatever its 3' end)
     internal_3p  the 3' end internally primed, the 5' end not: at a
                  terminus, or without a primer
     full         the 5' primer at a segment terminus
     fragment     placed on a segment, without a 5' primer

   so a read internally primed at both ends is internal_5p, and one with an
   internal deletion is deletion whatever its ends. The origin of each
   end is still counted apart (counter.h: the ends by origin, and the
   internal priming sites by end), whatever the category says.

   A fragment is a read placed on a segment which is not demonstrably a
   complete template: without a 5' primer it is a fragment however long
   it is (a broken molecule, or a truncated read). An unplaced fragment
   is any read the references place nowhere, other than an unplaced
   amplicon: reads which are not influenza at all, and reads which are
   influenza but too far from the references (a divergent virus, a
   lineage the references lack). Nothing here tells those two apart.
*/

#ifndef READ_COVER_H
#define READ_COVER_H

#include <stdbool.h>
#include <stddef.h>
#include "amplicon.h"
#include "fasta.h"
#include "reference.h"

/* the classes of a read for the coverage plot: where its amplicon
   started, and on which strand */
enum { COVER_TERMINAL_PLUS,   /* started at a segment end, plus strand */
       COVER_TERMINAL_MINUS,  /* started at a segment end, minus strand */
       COVER_INTERNAL_5P_PLUS,   /* internally primed, plus strand */
       COVER_INTERNAL_5P_MINUS,  /* internally primed, minus strand */
       COVER_INTERNAL_3P_PLUS,  /* the 3' end internally primed (the 5'
                                   end not), plus strand */
       COVER_INTERNAL_3P_MINUS, /* the same, minus strand */
       COVER_NO_PRIMER,       /* no primer at the 5' end (placed by the
                                 other end and the length, or by a probe
                                 from inside the read) */
       COVER_UNMAPPED,        /* a 5' primer, but its probe not located */
       COVER_DELETION,        /* both ends mapped, much farther apart than
                                 the template length: an internal deletion
                                 (e.g. a defective interfering genome) */
       COVER_N_CATEGORIES };

/* the categories of a read in the output (see above for which one a
   read gets) */
enum { READ_CATEGORY_TERMINAL_5P,      /* a 5' terminal read (any strand) */
       READ_CATEGORY_INTERNAL_5P,  /* the 5' end internally primed (any
                                   strand) */
       READ_CATEGORY_INTERNAL_3P,  /* the 3' end internally primed, the
                                      5' end not */
       READ_CATEGORY_DELETION,  /* an internal deletion */
       READ_CATEGORY_FRAGMENT,  /* placed on a segment, no 5' primer */
       READ_CATEGORY_UNPLACED_AMPLICON,  /* a complete amplicon of the
                                            length of a segment, on no
                                            segment of the references */
       READ_CATEGORY_UNPLACED_FRAGMENT,  /* placed on no segment, and not
                                            a complete amplicon of the
                                            length of one (or no
                                            references) */
       READ_N_CATEGORIES };

/* where a read lies on its reference */
typedef struct {
  bool located;       /* false: only <by_length> is set */
  /* not located, and a complete amplicon whose length is that of a
     segment: READ_CATEGORY_UNPLACED_AMPLICON */
  bool by_length;
  size_t cover;       /* COVER_* */
  size_t ref;         /* the index of the reference */
  /* the span [from, to), 0-based on the plus strand; it is not clamped
     to the reference */
  long from, to;
  /* COVER_DELETION: the flanks are [from, left_to) and [right_from, to) */
  long left_to, right_from;
  /* the bases of the read on the reference, [depth_from, depth_to): the
     span widened by the bases of the conserved terminus kept at an end
     located by its probe, which lie between the probe and the terminus of
     the segment (amplicon_end_t.terminus_kept). The coverage counts these;
     the flanks of a deletion are [depth_from, left_to) and
     [right_from, depth_to) */
  long depth_from, depth_to;
} read_cover_t;

/*
   Locate the read analyzed as <a> on the references <refs> (NULL: none,
   no read is then located); <set>: the reference set of the analysis,
   whose restrictions to some references and to a segment hold for the
   length match of a complete amplicon (NULL: none); false, with
   <cover>-><located> false, if the read cannot be located
*/
bool read_cover_locate(const fasta_t *refs, const reference_set_t *set,
    const amplicon_t *a, read_cover_t *cover);

/* The category (READ_CATEGORY_*) of a read */
size_t read_cover_category(const read_cover_t *cover);

/* The name of a category: full, internal_5p, internal_3p, deletion,
   fragment, unplaced_amplicon, unplaced_fragment */
const char* read_category_name(size_t category);

#endif
