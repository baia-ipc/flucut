/* (c) 2026 Giorgio Gonnella */

/*
   The cleavage site of the haemagglutinin, and where to find it in a
   read.

   The site is the last residues of HA1, where the protein is cut in
   two. In the highly pathogenic avian H5 and H7 viruses it is a run of
   basic residues (e.g. PQRERRRKR), encoded by an A/G-rich stretch; in
   the low pathogenic ones a single one (e.g. PQRETR). Several basic
   residues are the genotypic standard for high pathogenicity (WOAH
   Manual 3.3.4), so a consensus which is wrong there can lead to the
   wrong classification.

   That stretch is exactly the kind of low-complexity sequence the reads
   get wrong, by an insertion or a deletion, and an assembler called
   from few reads can carry such an error into the consensus: the
   reading frames of HA1 and of HA2 then differ and the motif is
   nonsense, or, with three bases too many, the run of basic residues
   is silently one residue longer.

   What the reads carry there is counted in cleavage-counts.h, which
   also says how far it can be trusted. Nothing here is assembled.

   Where it is read from
   ---------------------

   HA2 begins directly after the cleavage site with the fusion peptide
   (GLFGAIAG and a few variants, see CLEAVAGE_FUSION_PEPTIDE), which
   every haemagglutinin has and which lies outside the low-complexity
   stretch. Those bases of the HA reference are the anchor
   (anchor-site.h); the cleavage site is the CLEAVAGE_SITE_NT bases of
   the read immediately before it, read back in whole codons from the
   first base of HA2, so the frame is set by the anchor and no indel
   elsewhere in the read can shift it.
*/

#ifndef CLEAVAGE_SITE_H
#define CLEAVAGE_SITE_H

#include <stdbool.h>
#include <stddef.h>
#include "anchor-site.h"
#include "fasta.h"
#include "logger.h"
#include "reference.h"

/*
   The fusion peptide which starts HA2 and anchors the site
   (CLEAVAGE_FUSION_PEPTIDE), the bases of the anchor taken from the
   reference (CLEAVAGE_ANCHOR_NT) and the width of the site
   (CLEAVAGE_SITE_NT, the 20 codons before HA2): written by the build
   from metadata/markers.yaml, where the peptide and its variants are
   described.
*/
#include "markers-table.h"

#define CLEAVAGE_SITE_AA (CLEAVAGE_SITE_NT / 3)

/* the errors the anchor is reported against when a run starts (the
   rate a probe is searched with); it is searched in the reads with the
   rate of the run */
#define CLEAVAGE_ANCHOR_ERROR_RATE 0.2

/* the residues before HA2 which decide how a site reads (the last 8 of
   the CLEAVAGE_SITE_AA of the site) */
#define CLEAVAGE_CORE_AA 8

/* how a motif reads */
enum { CLEAVAGE_MULTIBASIC,  /* a run of basic residues (R, K) */
       CLEAVAGE_MONOBASIC,   /* one basic residue before HA2 */
       CLEAVAGE_UNREADABLE,  /* a stop codon or an ambiguous base in the
                                last CLEAVAGE_CORE_AA residues, or no
                                basic residue before HA2 */
       CLEAVAGE_N_READINGS };

/* How the residues <aa> read (CLEAVAGE_MULTIBASIC, ...), and how many
   of their last 6 are basic */
size_t cleavage_reading_of(const char *aa);
size_t cleavage_basic_residues(const char *aa);

/* The basic residues (R, K) in a run which ends with the last residue of
   <aa> (1 in the low pathogenic sites, e.g. PQRETR; 5 in PQRERRRKR).
   The tables of OFFLU count the critical basic residues the same way,
   but leave out the position -4 of the low pathogenic site, where it is
   a basic residue of a run (PQRKKR counts 3 there, 4 here) */
size_t cleavage_basic_run(const char *aa);

/* The name used in the reports */
const char* cleavage_reading_name(size_t reading);

/*
   The site of one HA reference: the anchor which finds it in a read,
   and the site the reference itself carries, which the reads are
   compared with. The reference of a sample is the one closest to its
   reads, so a majority of the reads which does not read like it means
   the sample holds the reads of more than one haemagglutinin.
*/
typedef struct {
  anchor_t anchor;
  char nt[CLEAVAGE_SITE_NT + 1];
  char aa[CLEAVAGE_SITE_AA + 1];
  size_t reading;                  /* CLEAVAGE_MULTIBASIC, ... */
  char fusion[CLEAVAGE_SITE_AA + 1];   /* the anchor, translated */
} cleavage_reference_t;

/* the sites of the HA references of a run, built once and shared */
typedef struct cleavage_anchors_t cleavage_anchors_t;

/*
   Build the anchors of the HA references of <references> (NULL: none),
   which <index> says the segment of; NULL if none of them has the
   fusion peptide (e.g. references which are not whole segments). The
   references must exist as long as the anchors are used.
*/
cleavage_anchors_t* cleavage_anchors_new(const fasta_t *references,
    const reference_index_t *index, Logger *logger);

/*
   The site of reference to use for a sample, among the references
   <allowed> (NULL: all of them; see auto_settings_choose_references()):
   that of the HA reference <chosen> for the sample (NULL: none chosen)
   if it has one, else that of the first HA reference allowed which has
   one, or NULL. The reads are compared with the site of this reference;
   each read is searched with the anchor of the HA reference it is
   placed on (see cleavage_anchors_of_read()).
*/
const cleavage_reference_t* cleavage_anchors_chosen(
    const cleavage_anchors_t *self, const bool *allowed, const bool *chosen);

/*
   The site whose anchor a read placed on the reference <ref> (-1: not
   placed) is searched with: that of its own reference if it is an HA
   reference with an anchor; <chosen> (the site of the sample, see
   cleavage_anchors_chosen()) if it is an HA reference without one, or
   the read is not placed; NULL, meaning the read is not searched, if
   its reference is not of the HA.
*/
const cleavage_reference_t* cleavage_anchors_of_read(
    const cleavage_anchors_t *self, const cleavage_reference_t *chosen,
    long ref);

/* How many of the references have an anchor */
size_t cleavage_anchors_n(const cleavage_anchors_t *self);

void cleavage_anchors_delete(cleavage_anchors_t *self);

#endif
