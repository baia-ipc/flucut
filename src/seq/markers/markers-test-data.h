/* (c) 2026 Giorgio Gonnella */

/* The synthetic references of the tests of the markers
   (markers-test.c, markers-references-test.c) */

#ifndef MARKERS_TEST_DATA_H
#define MARKERS_TEST_DATA_H


/* the synthetic references of the tests: the anchor of a marker in a
   little sequence of its segment, with what the marker reads beside it.
   The codons are the plainest ones of each residue */

/* PB2: MDVNPTLLFLKV, then 627 (E), then the anchor QSRMQFSS, LTV and a
   tail */
#define PB2_HEAD "ATGGATGTTAATCCTACTCTTCTTTTTCTTAAAGTT"
#define PB2_ANCHOR "CAATCTCGTATGCAATTTTCTTCT"
#define PB2_TAIL "CTTACTGTTAATGCTCCTAATTATAAAAAACTTTCTATGAATTCT"
#define PB2_627E PB2_HEAD "GAA" PB2_ANCHOR PB2_TAIL
#define PB2_627K PB2_HEAD "AAA" PB2_ANCHOR PB2_TAIL

/* NS1: the anchor DGRPSLPP and the C-terminus EKK* after it */
#define NS1_ANCHOR "GATGGTCGTCCTTCTCTTCCTCCT"
#define NS1_SEQ PB2_HEAD NS1_ANCHOR "GAAAAAAAATAA" \
                "GCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT"

/* NA: the anchor at its start, a stalk of ten residues and the second
   anchor HSNGTVKDR in the head */
#define NA_START "ATGAATCCTAATCAAAAAATTACT"
#define NA_STALK "GTTTCTCTTACTATTGCTACTATTTGTTTT"
#define NA_HEAD "CATTCTAATGGTACTGTTAAAGATCGT"
#define NA_SEQ NA_START NA_STALK NA_HEAD "GCTGCTGCTGCTGCT"

/* The reads of a sample whose second anchor differs from that of the
   reference in seven of its 24 bases, which is more than the errors a
   read is searched with, and whose stalk is 12 bases shorter: the
   stretch between the anchors is 42 bases instead of 54. The same
   second anchor six bases after the first one, where no stalk reaches,
   is a match too far from its place to be the anchor */
#define NA_HEAD_DIFFERENT "CACTCCAACGGGACCGTCAACGAT"
#define NA_STALK_SHORT "GTTTCTCTTACTATTGCT"
#define NA_TAIL "CGTGCTGCTGCTGCTGCT"
#define NA_SHORTER_STALK NA_START NA_STALK_SHORT NA_HEAD_DIFFERENT NA_TAIL
#define NA_ANCHOR_TOO_NEAR NA_START "GTTTCT" NA_HEAD_DIFFERENT NA_TAIL
/* the same read without the first anchor */
#define NA_NO_FIRST_ANCHOR "GCTGCTGCTGCTGCTGCTGCTGCT" NA_STALK_SHORT \
                           NA_HEAD_DIFFERENT NA_TAIL

/* the descriptions of the references (segments 1, 8 and 6; PB2 also of
   influenza B) */
#define DESC_PB2 \
  "Influenza A virus (A/test/2020(H5N1)) segment 1 polymerase PB2 (PB2) " \
  "gene, complete cds"
#define DESC_PB2_B \
  "Influenza B virus (B/test/2020) segment 2 polymerase PB2 (PB2) " \
  "gene, complete cds"
#define DESC_NS \
  "Influenza A virus (A/test/2020(H5N1)) segment 8 nonstructural protein " \
  "(NS) gene, complete cds"
#define DESC_NA \
  "Influenza A virus (A/test/2020(H5N1)) segment 6 neuraminidase (NA) " \
  "gene, complete cds"

/* HA: a head (12 codons), the site (8 codons, multibasic in the first
   reference and monobasic in the second; with the head the 20 codons
   of the site which is read) and the fusion peptide GLFGAIAG in codons
   which differ in every third base between the two */
#define HA_HEAD "ATGGATGTTAATCCTACTCTTCTTTTTCTTAAAGTT"
#define HA_SITE_HP "CGTGAACGTCGTCGTAAAAAACGT"   /* RERRRKKR */
#define HA_SITE_LP "CCTCAAATTGAAACTCGTGGTCGT"   /* PQIETRGR */
#define HA_FUSION_1 "GGTCTTTTTGGTGCTATTGCTGGT"
#define HA_FUSION_2 "GGCCTCTTCGGCGCCATCGCCGGC"
#define HA_TAIL "TTTATTGAAAATGGTTGGGAAGGTATGGTTGATGGTTGGTAT"

#endif
