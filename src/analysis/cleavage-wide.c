/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cleavage-wide.h"
#include "codons.h"
#include "test.h"

/* FNV-1a over the residues */
static size_t hash(const char *aa) {
  size_t h = 2166136261u;
  for (size_t i = 0; i < CLEAVAGE_WIDE_AA; i++) {
    h ^= (unsigned char)aa[i];
    h *= 16777619u;
  }
  return h;
}

/* the slot of <aa>: the one holding it, or the first empty one after its
   place */
static size_t slot_of(const cleavage_wide_t *self, const char *aa) {
  size_t s = hash(aa) & (CLEAVAGE_WIDE_SLOTS - 1);
  while (self->slots[s] != 0 &&
         memcmp(self->entries[self->slots[s] - 1].aa, aa,
                CLEAVAGE_WIDE_AA) != 0)
    s = (s + 1) & (CLEAVAGE_WIDE_SLOTS - 1);
  return s;
}

static void add_reads(cleavage_wide_t *self, const char *aa, size_t reads) {
  self->reads += reads;
  size_t s = slot_of(self, aa);
  if (self->slots[s] != 0) {
    self->entries[self->slots[s] - 1].reads += reads;
    return;
  }
  if (self->n == CLEAVAGE_WIDE_MOTIFS) {
    self->overflow += reads;
    return;
  }
  memcpy(self->entries[self->n].aa, aa, CLEAVAGE_WIDE_AA);
  self->entries[self->n].aa[CLEAVAGE_WIDE_AA] = '\0';
  self->entries[self->n].reads = reads;
  self->n++;
  self->slots[s] = self->n;
}

void cleavage_wide_add(cleavage_wide_t *self, const char *nt) {
  assert(self != NULL);
  assert(nt != NULL);
  char aa[CLEAVAGE_WIDE_AA + 1];
  codons_translate(nt, CLEAVAGE_WIDE_NT, aa);
  add_reads(self, aa, 1);
}

void cleavage_wide_merge(cleavage_wide_t *self, const cleavage_wide_t *other) {
  assert(self != NULL);
  assert(other != NULL);
  self->overflow += other->overflow;
  self->reads += other->overflow;
  for (size_t i = 0; i < other->n; i++)
    add_reads(self, other->entries[i].aa, other->entries[i].reads);
}

void cleavage_wide_save(const cleavage_wide_t *self, FILE *file) {
  assert(self != NULL);
  assert(file != NULL);
  if (self->overflow > 0)
    fprintf(file, "cleavage-wide-over %zu\n", self->overflow);
  for (size_t i = 0; i < self->n; i++)
    fprintf(file, "cleavage-wide %s %zu\n", self->entries[i].aa,
            self->entries[i].reads);
}

bool cleavage_wide_load_line(cleavage_wide_t *self, const char *line) {
  assert(self != NULL);
  assert(line != NULL);
  if (strncmp(line, "cleavage-wide-over ", 19) == 0) {
    size_t n = strtoull(line + 19, NULL, 10);
    self->overflow += n;
    self->reads += n;
    return true;
  }
  if (strncmp(line, "cleavage-wide ", 14) != 0)
    return false;
  const char *aa = line + 14;
  const char *sep = strchr(aa, ' ');
  if (sep == NULL || (size_t)(sep - aa) != CLEAVAGE_WIDE_AA)
    return false;
  char residues[CLEAVAGE_WIDE_AA + 1];
  memcpy(residues, aa, CLEAVAGE_WIDE_AA);
  residues[CLEAVAGE_WIDE_AA] = '\0';
  add_reads(self, residues, strtoull(sep + 1, NULL, 10));
  return true;
}

bool cleavage_wide_majority(const cleavage_wide_t *self, char *aa,
    size_t *reads) {
  assert(self != NULL);
  assert(aa != NULL);
  assert(reads != NULL);
  if (self->n == 0)
    return false;
  size_t best = 0;
  for (size_t i = 1; i < self->n; i++)
    if (self->entries[i].reads > self->entries[best].reads ||
        (self->entries[i].reads == self->entries[best].reads &&
         strcmp(self->entries[i].aa, self->entries[best].aa) < 0))
      best = i;
  memcpy(aa, self->entries[best].aa, CLEAVAGE_WIDE_AA + 1);
  *reads = self->entries[best].reads;
  return true;
}

/* --- unit tests --- */

/* 20 codons: the residues SSSSSSSSSSPQRERRRKKR */
static void wide_motif(char *nt, const char *aa) {
  size_t k = 0;
  for (size_t i = 0; i < CLEAVAGE_WIDE_AA; i++) {
    const char *codon;
    switch (aa[i]) {
      case 'S': codon = "TCT"; break;
      case 'P': codon = "CCT"; break;
      case 'Q': codon = "CAA"; break;
      case 'R': codon = "AGA"; break;
      case 'E': codon = "GAA"; break;
      case 'K': codon = "AAA"; break;
      case 'T': codon = "ACT"; break;
      default: codon = "NNN"; break;
    }
    memcpy(nt + k, codon, 3);
    k += 3;
  }
  nt[k] = '\0';
}

void cleavage_wide_test(void) {
  static cleavage_wide_t a, b;
  memset(&a, 0, sizeof(a));
  memset(&b, 0, sizeof(b));
  char nt[CLEAVAGE_WIDE_NT + 1], aa[CLEAVAGE_WIDE_AA + 1];
  size_t reads;
  test_assert(!cleavage_wide_majority(&a, aa, &reads));
  wide_motif(nt, "SSSSSSSSSSPQRERRRKKR");
  for (int i = 0; i < 7; i++)
    cleavage_wide_add(&a, nt);
  wide_motif(nt, "SSSSSSSSSSSSSSPQRETR");
  for (int i = 0; i < 3; i++)
    cleavage_wide_add(&a, nt);
  test_eq_size(a.reads, 10);
  test_eq_size(a.n, 2);
  test_assert(cleavage_wide_majority(&a, aa, &reads));
  test_eq_str(aa, "SSSSSSSSSSPQRERRRKKR");
  test_eq_size(reads, 7);

  /* merged and saved counts give the same */
  for (int i = 0; i < 5; i++)
    cleavage_wide_add(&b, nt);
  cleavage_wide_merge(&a, &b);
  test_eq_size(a.reads, 15);
  test_assert(cleavage_wide_majority(&a, aa, &reads));
  test_eq_str(aa, "SSSSSSSSSSSSSSPQRETR");
  test_eq_size(reads, 8);
  char *buffer = NULL;
  size_t size = 0;
  FILE *f = open_memstream(&buffer, &size);
  cleavage_wide_save(&a, f);
  fclose(f);
  static cleavage_wide_t c;
  memset(&c, 0, sizeof(c));
  char *line = strtok(buffer, "\n");
  while (line != NULL) {
    test_assert(cleavage_wide_load_line(&c, line));
    line = strtok(NULL, "\n");
  }
  free(buffer);
  test_eq_size(c.reads, 15);
  test_eq_size(c.n, 2);
  test_assert(!cleavage_wide_load_line(&c, "cleavage SSSSSSSSSSSSSSPQRETR 3"));
}
