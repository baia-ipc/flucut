/* (c) 2026 Giorgio Gonnella */

/*
   The cleavage site read over a wider window.

   The site which is judged (cleavage-counts.h) is the 8 residues before
   HA2. The motifs OFFLU lists (cleavage-listed.h) are up to 17 residues
   long, so to compare the reads with them the same reads are also read
   over CLEAVAGE_WIDE_NT bases before the anchor. A read counts here only
   if it carries all of them; the reads are gathered by the residues
   they carry, in a table bounded as the others are, so the memory does
   not depend on the number of reads.

   Nothing here is judged: the verdict rests on the site of the narrow
   window, and the wide window only says which listed motif the reads
   carry.
*/

#ifndef CLEAVAGE_WIDE_H
#define CLEAVAGE_WIDE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include "markers-table.h"

#define CLEAVAGE_WIDE_AA (CLEAVAGE_WIDE_NT / 3)
#define CLEAVAGE_WIDE_MOTIFS 256
#define CLEAVAGE_WIDE_SLOTS 512

typedef struct {
  size_t reads;                    /* reads counted, with the overflow */
  size_t overflow;                 /* reads whose residues found no slot */
  size_t n;
  struct {
    char aa[CLEAVAGE_WIDE_AA + 1];
    size_t reads;
  } entries[CLEAVAGE_WIDE_MOTIFS];
  size_t slots[CLEAVAGE_WIDE_SLOTS];   /* entry + 1, 0 empty */
} cleavage_wide_t;

/* Count the residues of the <nt> (CLEAVAGE_WIDE_NT bases) of a read */
void cleavage_wide_add(cleavage_wide_t *self, const char *nt);

/* Add what <other> counted */
void cleavage_wide_merge(cleavage_wide_t *self, const cleavage_wide_t *other);

/* Save to <file>, and load one of its lines (as counter_save()); false if
   the line is not one */
void cleavage_wide_save(const cleavage_wide_t *self, FILE *file);
bool cleavage_wide_load_line(cleavage_wide_t *self, const char *line);

/*
   The most frequent residues: copied to <aa> (room for
   CLEAVAGE_WIDE_AA + 1), with the reads carrying them in <reads>. False
   if no read was counted.
*/
bool cleavage_wide_majority(const cleavage_wide_t *self, char *aa,
    size_t *reads);

/* Unit tests */
void cleavage_wide_test(void);

#endif
