/* (c) 2026 Giorgio Gonnella */

/*
   The cleavage-site motifs listed by OFFLU.

   The WOAH Manual (chapter 3.3.4) takes a motif identical to a
   previously reported high pathogenicity motif as the genotypic standard
   for high pathogenicity, requires an intravenous pathogenicity test for
   a new motif, and leaves an ambiguous one to a reference laboratory.
   OFFLU keeps the list of the reported motifs of the H5 and H7
   haemagglutinin (metadata/cleavage_motifs.yaml).

   A motif read from the reads is looked up in that list. The motif is
   the residues before HA2 as far as the reads were read (CLEAVAGE_WIDE_NT
   bases, wider than the site which is judged), and a listed motif
   matches when the residues end with it: every listed motif begins at the
   proline which opens the site and ends at the cleavage, so what lies
   before it is the haemagglutinin outside the site. When several listed
   motifs match, the longest decides.

   This says which of the listed motifs the reads carry. It does not say
   that the virus is highly pathogenic, and "not listed" does not say it
   is not.
*/

#ifndef CLEAVAGE_LISTED_H
#define CLEAVAGE_LISTED_H

#include <stddef.h>

/* the phenotype a row of the list gives its motif; the same motif may be
   listed with both (a motif listed as LP in one virus and HP in another,
   or as LP/HP) */
enum { CLEAVAGE_LISTED_LOW,        /* LP */
       CLEAVAGE_LISTED_HIGH,       /* HP */
       CLEAVAGE_LISTED_VARIABLE };  /* LP/HP: both, in one row */

/* one row of the list (metadata/cleavage_motifs.yaml) */
typedef struct {
  const char *aa;        /* the residues, as listed */
  const char *subtype;   /* H5 or H7 */
  size_t phenotype;      /* CLEAVAGE_LISTED_* */
  size_t table;          /* 1, 2 or 3 of the document */
  const char *source;    /* the virus, clade or group of the row */
} cleavage_listed_t;

/* what a motif is in the list */
enum { CLEAVAGE_NOT_LISTED,
       CLEAVAGE_LISTED_AS_LOW,      /* all the rows of the motif are LP */
       CLEAVAGE_LISTED_AS_HIGH,     /* all are HP */
       CLEAVAGE_LISTED_AS_BOTH,     /* LP and HP rows, or an LP/HP row */
       CLEAVAGE_N_LISTINGS };

typedef struct {
  size_t listing;          /* CLEAVAGE_NOT_LISTED, ... */
  const char *aa;          /* the listed motif that matched (NULL: none) */
  const char *subtype;     /* H5, H7, or H5/H7 if it is listed for both */
  size_t rows;             /* rows of the list carrying it */
} cleavage_listed_match_t;

/* The rows of the list */
size_t cleavage_listed_n(void);
const cleavage_listed_t* cleavage_listed_row(size_t i);

/*
   Look up the residues <aa> (the ones before HA2, last residue last):
   the longest listed motif they end with
*/
void cleavage_listed_find(const char *aa, cleavage_listed_match_t *out);

/*
   The rows of the list that carry the listed motif <aa> (the aa of a
   match): up to <max> pointers, in the order of the list; returns how
   many rows there are
*/
size_t cleavage_listed_entries(const char *aa, const cleavage_listed_t **out,
    size_t max);

/* LP, HP or LP/HP, as the list writes it */
const char* cleavage_listed_phenotype_name(size_t phenotype);

/* The name used in the reports: not_listed, listed_low, listed_high,
   listed_both */
const char* cleavage_listing_name(size_t listing);

/* Unit tests */
void cleavage_listed_test(void);

#endif
