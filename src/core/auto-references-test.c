/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "auto-references.h"
#include "auto-references-test.h"
#include "fasta.h"
#include "file.h"
#include "logger.h"
#include "reference.h"
#include "reference-index.h"
#include "strutils.h"
#include "test.h"

/* the length of the references and of the reads; the reads are
   placed at the start of a reference, so that their 8 probes (see
   auto_settings_choose_references) lie at 25, 75, ..., 375 */
enum { REF_LEN = 432, N_REFS = 4 };

static void random_seq(char *seq, size_t len, unsigned long state) {
  for (size_t i = 0; i < len; i++) {
    state = state * 6364136223846793005UL + 1442695040888963407UL;
    seq[i] = "ACGT"[(state >> 33) & 3];
  }
  seq[len] = '\0';
}

/* write <n> times the read <seq> to <f> */
static void write_reads(FILE *f, const char *seq, size_t n) {
  for (size_t i = 0; i < n; i++) {
    fprintf(f, "@r%zu\n%s\n+\n", i, seq);
    for (size_t j = 0; j < REF_LEN; j++)
      fputc('I', f);
    fputc('\n', f);
  }
}

/* the references chosen from the reads of <path> by <config>, into
   <allowed> and <chosen> (to be freed by the caller) */
static void choose(const trimmer_config_t *config, const char *path,
    bool **allowed, bool **chosen, Logger *logger) {
  *allowed = auto_settings_choose_references(config, path, NULL, NULL,
                                             chosen, logger);
}

void auto_references_test(const char *tmpdir) {
  /* two HA references of one subtype (0 and 1), two M references (2
     and 3) */
  static char seqs[N_REFS][REF_LEN + 1];
  for (size_t i = 0; i < N_REFS; i++)
    random_seq(seqs[i], REF_LEN, 11 + i);
  fasta_record_t records[N_REFS] = {
    {.name = "ha0", .seq = seqs[0], .seq_len = REF_LEN,
     .description = "(A/test/1/2000(H9N2)) segment 4 hemagglutinin (HA)"},
    {.name = "ha1", .seq = seqs[1], .seq_len = REF_LEN,
     .description = "(A/test/2/2000(H9N2)) segment 4 hemagglutinin (HA)"},
    {.name = "m2", .seq = seqs[2], .seq_len = REF_LEN,
     .description = "(A/test/1/2000(H9N2)) segment 7 matrix (M)"},
    {.name = "m3", .seq = seqs[3], .seq_len = REF_LEN,
     .description = "(A/test/2/2000(H9N2)) segment 7 matrix (M)"}};
  fasta_t fa = {.records = records, .n_records = N_REFS};
  reference_index_t *index = reference_index_new(&fa);
  trimmer_config_t config = {.references = &fa, .index = index,
      .probe_len = REFERENCE_DEFAULT_PROBE_LEN,
      .probe_error_rate = REFERENCE_DEFAULT_MAX_ERROR_RATE};
  Logger *logger = new_logger(stderr, LOG_ERROR);
  char *path = path_join(tmpdir, "ar-reads.fastq");
  bool *allowed, *chosen;
  /* every reference kept: in the HA the first 3 probes of each read
     vote for ha0, the other 5 for ha1, which leads (all the votes are of
     one subtype) with ha0 as close; the chosen reference is still
     reported */
  {
    char read[REF_LEN + 1];
    memcpy(read, seqs[0], 160);
    memcpy(read + 160, seqs[1] + 160, REF_LEN - 160);
    read[REF_LEN] = '\0';
    FILE *f = fopen(path, "w");
    test_assert(f != NULL);
    write_reads(f, read, 10);
    fclose(f);
    choose(&config, path, &allowed, &chosen, logger);
    test_assert(allowed != NULL && chosen != NULL);
    test_assert(allowed[0] && allowed[1] && allowed[2] && allowed[3]);
    test_assert(!chosen[0] && chosen[1]);
    free(allowed);
    free(chosen);
  }
  /* a segment without a clear lead reads on: in the first
     AUTO_REFERENCE_READS reads the M is split evenly between m2 and m3,
     and ha1 leads clearly; the reads after them are of m3 and of ha0.
     The M is decided by all the reads (m3, without m2), the HA by the
     first ones alone (ha1, without ha0). */
  {
    FILE *f = fopen(path, "w");
    test_assert(f != NULL);
    write_reads(f, seqs[2], 600);
    write_reads(f, seqs[3], 600);
    write_reads(f, seqs[1], AUTO_REFERENCE_READS - 1200);
    write_reads(f, seqs[3], 1000);
    write_reads(f, seqs[0], 1000);
    fclose(f);
    choose(&config, path, &allowed, &chosen, logger);
    test_assert(allowed != NULL && chosen != NULL);
    test_assert(!allowed[0] && allowed[1] && chosen[1]);
    test_assert(!allowed[2] && allowed[3] && chosen[3]);
    free(allowed);
    free(chosen);
  }
  remove(path);
  free(path);
  delete_logger(logger);
  reference_index_delete(index);
}
