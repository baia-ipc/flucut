/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "amplicon.h"
#include "counter.h"
#include "fasta.h"
#include "fastq-reader.h"
#include "reference.h"
#include "scheme.h"
#include "strbuf.h"
#include "test.h"
#include "trimmer-test.h"
#include "trimmer.h"

/* a batch of one record */
static void one_record(fastq_batch_t *batch, const char *title,
    const char *seq) {
  strbuf_clear(&batch->data);
  size_t len = strlen(seq);
  if (batch->records_cap == 0) {
    XMALLOC(batch->records, sizeof(fastq_record_t));
    batch->records_cap = 1;
  }
  fastq_record_t *r = batch->records;
  r->title_from = 0;
  r->title_len = strlen(title);
  strbuf_append_str(&batch->data, title);
  r->seq_from = batch->data.len;
  r->seq_len = len;
  strbuf_append_str(&batch->data, seq);
  r->qual_from = batch->data.len;
  for (size_t i = 0; i < len; i++)
    strbuf_append_char(&batch->data, (char)('!' + (char)(i % 40)));
  r->qual_missing = false;
  batch->n_records = 1;
}

/* the reverse complement of <seq> into <out> (A, C, G, T only) */
static void test_reverse(const char *seq, char *out) {
  size_t len = strlen(seq);
  for (size_t i = 0; i < len; i++) {
    char b = seq[len - 1 - i];
    out[i] = b == 'A' ? 'T' : b == 'C' ? 'G' : b == 'G' ? 'C' : 'A';
  }
  out[len] = '\0';
}

/* a read whose 3' primer annealed inside the segment of test_categories
   (<interior>), 90 bases from its start, where the genome beside
   it is the 3' end of the primer (CCTT), on each strand: written to the
   output of internal_3p (<out>, by category), its whole 3' primer
   removed and nothing else, as a read whose 3' end is internally primed
   was trimmed before it had a category */
static void test_three_prime(trimmer_t *tr, fastq_batch_t *batch,
    strbuf_t *out, counter_t *counts, const char *interior) {
  const char *uni12 = "AGCAAAAGCAGG";
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";
  char read[512], minus[512], expected[512];
  snprintf(read, sizeof(read), "%s%.90s%s", uni12, interior, rc13);
  test_reverse(read, minus);
  strbuf_t *o = out + READ_CATEGORY_INTERNAL_3P;
  size_t before = counter_reads(counts)->written[READ_CATEGORY_INTERNAL_3P];
  one_record(batch, "end", read);
  trimmer_run(tr, batch, 0, 1, out, counts);
  strbuf_append_char(o, '\0');
  snprintf(expected, sizeof(expected), "@end\tfs:Z:+\tfl:Z:uni12r\t"
           "ol:Z:terminal\tml:Z:seg:13:+\tfr:Z:mbtuni-13\t"
           "or:Z:internal\tmr:Z:seg:102:-\tct:Z:internal_3p\ttl:i:0\t"
           "tr:i:23\n%s%.90s\n", uni12, interior);
  test_eq_mem(o->s, strlen(expected), expected);
  strbuf_clear(o);
  one_record(batch, "end", minus);
  trimmer_run(tr, batch, 0, 1, out, counts);
  strbuf_append_char(o, '\0');
  snprintf(read, sizeof(read), "%s%.90s", uni12, interior);
  test_reverse(read, minus);
  snprintf(expected, sizeof(expected), "@end\tfs:Z:-\tfl:Z:uni12r\t"
           "ol:Z:terminal\tml:Z:seg:13:+\tfr:Z:mbtuni-13\t"
           "or:Z:internal\tmr:Z:seg:102:-\tct:Z:internal_3p\ttl:i:23\t"
           "tr:i:0\n%s\n", minus);
  test_eq_mem(o->s, strlen(expected), expected);
  strbuf_clear(o);
  /* the 3' end primed by the Uni12 primer, facing the layout (one error
     in its 5' half): the tags of that primer, ff, of and mf */
  snprintf(read, sizeof(read), "%s%.90sCCTGCTATTGCT", uni12, interior);
  one_record(batch, "facing", read);
  trimmer_run(tr, batch, 0, 1, out, counts);
  strbuf_append_char(o, '\0');
  snprintf(expected, sizeof(expected), "@facing\tfs:Z:+\tfl:Z:uni12r\t"
           "ol:Z:terminal\tml:Z:seg:13:+\tff:Z:uni12r\tof:Z:internal\t"
           "mf:Z:seg:102:-\tct:Z:internal_3p\ttl:i:0\ttr:i:12\n%s%.90s\n",
           uni12, interior);
  test_eq_mem(o->s, strlen(expected), expected);
  strbuf_clear(o);
  test_eq_size(counter_reads(counts)->written[READ_CATEGORY_INTERNAL_3P],
               before + 3);
  test_eq_size(counter_reads(counts)->facing[ORIGIN_INTERNAL], 1);
}

/* the category of the reads: the tag, and the records written apart by
   category */
static void test_categories(const scheme_t *sc) {
  /* the interior of a segment (not similar to the primers) */
  const char *interior =
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG"
    "CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC"
    "TGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC"
    "GCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAA"
    "CTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT";
  const char *uni12 = "AGCAAAAGCAGG";
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";
  char segment[512], read[512];
  snprintf(segment, sizeof(segment), "%s%sCCTTGTTTCTACT", uni12, interior);
  fasta_record_t record = {.name = "seg", .description = "",
                           .seq = segment, .seq_len = strlen(segment)};
  fasta_t fa = {.records = &record, .n_records = 1};
  reference_index_t *index = reference_index_new(&fa);
  trimmer_config_t config = {.scheme = sc, .max_errors = 0.1,
      .policy = TRIM_TERMINUS, .window = AMPLICON_DEFAULT_WINDOW,
      .references = &fa, .index = index,
      .probe_len = REFERENCE_DEFAULT_PROBE_LEN,
      .probe_error_rate = REFERENCE_DEFAULT_MAX_ERROR_RATE,
      .terminal_window = REFERENCE_DEFAULT_TERMINAL_WINDOW,
      .min_length = 1, .tags = true, .read_markers = true};
  /* This fixture has no marker anchors, so marker switch behavior is
     covered through the program output case. */
  test_eq_size(trimmer_n_outputs(&config), 1);
  trimmer_t *tr = trimmer_new(&config);
  fastq_batch_t batch;
  fastq_batch_init(&batch);
  strbuf_t out[TRIMMER_MAX_OUTPUTS];
  for (size_t k = 0; k < TRIMMER_MAX_OUTPUTS; k++)
    strbuf_init(out + k);
  counter_t *counts = counter_new(sc, &fa);
  /* a 5' terminal read, then an internally primed one: both in the only
     output, each with the tag of its category */
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  one_record(&batch, "whole", read);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior + 150, rc13);
  one_record(&batch, "inside", read);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  strbuf_append_char(out, '\0');
  test_assert(strstr(out[0].s, "\tct:Z:terminal_5p\ttl:i:") != NULL);
  test_assert(strstr(out[0].s, "\tct:Z:internal_5p\ttl:i:") != NULL);
  test_eq_size(out[1].len, 0);
  trimmer_delete(tr);
  /* written apart: each read in the output of its category */
  config.by_category = true;
  test_eq_size(trimmer_n_outputs(&config), READ_N_CATEGORIES);
  tr = trimmer_new(&config);
  strbuf_clear(out);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  one_record(&batch, "whole", read);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  test_eq_mem(out[READ_CATEGORY_TERMINAL_5P].s, 7, "@whole\t");
  test_eq_mem(out[READ_CATEGORY_INTERNAL_5P].s, 8, "@inside\t");
  test_eq_size(out[READ_CATEGORY_DELETION].len, 0);
  test_eq_size(out[READ_CATEGORY_FRAGMENT].len, 0);
  test_eq_size(out[READ_CATEGORY_UNPLACED_FRAGMENT].len, 0);
  test_eq_size(out[READ_CATEGORY_INTERNAL_3P].len, 0);
  test_three_prime(tr, &batch, out, counts, interior);
  /* the Uni12 primer facing the layout at the 3' end: with
     --internal-primers keep its conserved terminus stays in the read
     (the whole primer here: it has no tail), by default it is removed */
  config.keep.internal_primers = true;
  trimmer_t *kept_primers = trimmer_new(&config);
  config.keep.internal_primers = false;
  {
    char facing[512], expected[1024];
    snprintf(facing, sizeof(facing), "%s%.90sCCTGCTATTGCT", uni12, interior);
    strbuf_t *o = out + READ_CATEGORY_INTERNAL_3P;
    strbuf_clear(o);
    one_record(&batch, "facing", facing);
    trimmer_run(kept_primers, &batch, 0, 1, out, counts);
    strbuf_append_char(o, '\0');
    snprintf(expected, sizeof(expected), "@facing\tfs:Z:+\tfl:Z:uni12r\t"
             "ol:Z:terminal\tml:Z:seg:13:+\tff:Z:uni12r\tof:Z:internal\t"
             "mf:Z:seg:102:-\tct:Z:internal_3p\ttl:i:0\ttr:i:0\n%s\n",
             facing);
    test_eq_mem(o->s, strlen(expected), expected);
    strbuf_clear(o);
  }
  trimmer_delete(kept_primers);
  /* a read with an internal deletion (the bases 90 to 209 of the
     interior are missing): written whole */
  char flanks[512];
  snprintf(flanks, sizeof(flanks), "%.90s%s", interior, interior + 210);
  snprintf(read, sizeof(read), "%s%s%s", uni12, flanks, rc13);
  one_record(&batch, "deleted x=1", read);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  strbuf_t *del = out + READ_CATEGORY_DELETION;
  test_eq_mem(del->s, 13, "@deleted x=1\t");
  strbuf_append_char(del, '\0');
  test_assert(strstr(del->s, "\tjf:Z:") == NULL);
  test_assert(strstr(del->s, flanks) != NULL);
  test_eq_size(counter_reads(counts)->cut, 0);
  trimmer_delete(tr);
  /* cut at the junction: two records, the two flanks, which together
     are the kept part of the read, the template with the conserved
     termini (the junction can be a few bases from
     where it was made, if the bases beside it are the same on its two
     sides) */
  char kept[512];
  snprintf(kept, sizeof(kept), "%s%sCCTTGTTTCTACT", uni12, flanks);
  config.deletions = READS_CUT;
  tr = trimmer_new(&config);
  strbuf_clear(del);
  size_t written = counter_reads(counts)->written[READ_CATEGORY_DELETION];
  trimmer_run(tr, &batch, 0, 1, out, counts);
  strbuf_append_char(del, '\0');
  test_eq_mem(del->s, 16, "@deleted_j1 x=1\t");
  const char *second = strstr(del->s, "\n@deleted_j2 x=1\t");
  test_assert(second != NULL);
  test_assert(strstr(del->s, "\tct:Z:deletion\t") != NULL);
  test_assert(strstr(del->s, "\tjf:Z:1/2\n") != NULL);
  test_assert(second != NULL && strstr(second, "\tjf:Z:2/2\n") != NULL);
  if (second != NULL) {
    const char *seq1 = strchr(del->s, '\n') + 1,
               *seq2 = strchr(second + 1, '\n') + 1;
    size_t len1 = strcspn(seq1, "\n"), len2 = strcspn(seq2, "\n");
    char joined[512];
    snprintf(joined, sizeof(joined), "%.*s%.*s", (int)len1, seq1,
             (int)len2, seq2);
    test_eq_size(len1 + len2, strlen(kept));
    test_eq_mem(joined, strlen(kept), kept);
    test_assert(len1 >= 97 && len1 <= 107);
    /* the qualities are cut with the bases */
    test_eq_mem(seq1 + len1 + 1, 2, "+\n");
    test_eq_size(strcspn(seq1 + len1 + 3, "\n"), len1);
  }
  test_eq_size(counter_reads(counts)->cut, 1);
  test_eq_size(counter_reads(counts)->written[READ_CATEGORY_DELETION],
               written + 2);
  /* the reads of the other categories are written as without the
     option */
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  one_record(&batch, "whole", read);
  strbuf_clear(out + READ_CATEGORY_TERMINAL_5P);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  test_eq_mem(out[READ_CATEGORY_TERMINAL_5P].s, 7, "@whole\t");
  test_eq_size(counter_reads(counts)->cut, 1);
  /* the read of the minus strand: the flank 1 is the one before the
     junction in the read, the reverse complement of the right flank */
  char minus[512];
  snprintf(read, sizeof(read), "%s%s%s", uni12, flanks, rc13);
  size_t read_len = strlen(read);
  for (size_t i = 0; i < read_len; i++) {
    char b = read[read_len - 1 - i];
    minus[i] = b == 'A' ? 'T' : b == 'C' ? 'G' : b == 'G' ? 'C' : 'A';
  }
  minus[read_len] = '\0';
  one_record(&batch, "deleted", minus);
  strbuf_clear(del);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  strbuf_append_char(del, '\0');
  test_eq_mem(del->s, 12, "@deleted_j1\t");
  second = strstr(del->s, "\n@deleted_j2\t");
  test_assert(second != NULL);
  if (second != NULL) {
    const char *seq1 = strchr(del->s, '\n') + 1,
               *seq2 = strchr(second + 1, '\n') + 1;
    size_t len1 = strcspn(seq1, "\n"), len2 = strcspn(seq2, "\n");
    test_eq_size(len1 + len2, strlen(kept));
    test_assert(len1 >= 98 && len1 <= 108);
    /* (the flank 2 ends with the reverse complement of the first
       bases of the segment) */
    test_eq_mem(seq2 + len2 - 12, 12, "CCTGCTTTTGCT");
  }
  test_eq_size(counter_reads(counts)->cut, 2);
  test_eq_size(counter_reads(counts)->cut_again, 0);
  /* a short deletion next to the junction too (the bases 50 to 59 of the
     interior, 30 bases before it): three pieces, cut at both */
  char flanks2[512];
  snprintf(flanks2, sizeof(flanks2), "%.50s%.30s%s", interior,
           interior + 60, interior + 210);
  snprintf(read, sizeof(read), "%s%s%s", uni12, flanks2, rc13);
  one_record(&batch, "twice", read);
  strbuf_clear(del);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  strbuf_append_char(del, '\0');
  test_eq_mem(del->s, 10, "@twice_j1\t");
  test_assert(strstr(del->s, "\tjf:Z:1/3\n") != NULL);
  test_assert(strstr(del->s, "\n@twice_j2\t") != NULL);
  test_assert(strstr(del->s, "\n@twice_j3\t") != NULL);
  test_assert(strstr(del->s, "\tjf:Z:3/3\n") != NULL);
  test_eq_size(counter_reads(counts)->cut, 3);
  test_eq_size(counter_reads(counts)->cut_again, 1);
  trimmer_delete(tr);
  /* filtered out: counted, not written, the other categories written */
  bool filtered[READ_N_CATEGORIES] = {false};
  filtered[READ_CATEGORY_DELETION] = true;
  config.deletions = READS_FILTER;
  config.filtered = filtered;
  tr = trimmer_new(&config);
  strbuf_clear(del);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  test_eq_size(del->len, 0);
  test_eq_size(counter_reads(counts)->filtered[READ_CATEGORY_DELETION], 1);
  snprintf(read, sizeof(read), "%s%s%s", uni12, interior, rc13);
  one_record(&batch, "whole", read);
  strbuf_clear(out + READ_CATEGORY_TERMINAL_5P);
  trimmer_run(tr, &batch, 0, 1, out, counts);
  test_eq_mem(out[READ_CATEGORY_TERMINAL_5P].s, 7, "@whole\t");
  trimmer_delete(tr);
  /* Marker work can be disabled without affecting trimming. */
  config.filtered = NULL;
  config.read_markers = false;
  tr = trimmer_new(&config);
  marker_counts_clear((marker_counts_t *)counter_markers(counts));
  trimmer_run(tr, &batch, 0, 1, out, counts);
  const marker_counts_t *mc = counter_markers(counts);
  for (size_t m = 0; m < MARKER_N_MARKERS; m++)
    test_eq_size(mc->markers[m].searched, 0);
  trimmer_delete(tr);
  counter_delete(counts);
  for (size_t k = 0; k < TRIMMER_MAX_OUTPUTS; k++)
    strbuf_free(out + k);
  fastq_batch_free(&batch);
  reference_index_delete(index);
}

void trimmer_test(void) {
  Logger *logger = new_logger(stderr, LOG_ERROR);
  scheme_t *sc = scheme_new_builtin(SCHEME_DEFAULT, logger);
  const char *uni12 = "AGCAAAAGCAGG";
  const char *rc13 = "CCTTGTTTCTACTGATCACGCGT";
  const char *body = "GGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAAGGTTCCAA";
  trimmer_config_t config = {.scheme = sc, .max_errors = 0.1,
      .policy = TRIM_PRIMER, .window = AMPLICON_DEFAULT_WINDOW,
      .references = NULL, .min_length = 1, .tags = true,
      .read_markers = true};
  trimmer_t *tr = trimmer_new(&config);
  fastq_batch_t batch;
  fastq_batch_init(&batch);
  strbuf_t out;
  strbuf_init(&out);
  counter_t *counts = counter_new(sc, NULL);
  const counter_reads_t *stats = counter_reads(counts);
  char read[256], expected[512];

  /* a read with both primers: the body is written, the qualities are
     cut with the sequence, the tags tell what was removed */
  snprintf(read, sizeof(read), "%s%s%s", uni12, body, rc13);
  one_record(&batch, "r1 x=1", read);
  trimmer_run(tr, &batch, 0, 1, &out, counts);
  snprintf(expected, sizeof(expected),
           "@r1 x=1\tfs:Z:+\tfl:Z:uni12r\tfr:Z:mbtuni-13\ttl:i:12"
           "\ttr:i:23\n%s\n+\n", body);
  test_eq_mem(out.s, strlen(expected), expected);
  test_eq_mem(out.s + strlen(expected), 3, "-./");
  test_eq_size(stats->reads_out, 1);
  test_eq_size(stats->bases_out, strlen(body));
  test_eq_size(stats->n_ends[2], 1);
  test_eq_size(lengths_count(counter_lengths(counts), 0,
                             strlen(body) / LENGTHS_BIN), 1);

  /* two amplicons in a read: one record for each, the name followed
     by the number of the part */
  config.chimeras = READS_CUT;
  trimmer_t *split = trimmer_new(&config);
  snprintf(read, sizeof(read), "%s%s%s%s%s%s", uni12, body, rc13, "ACGT",
           uni12, body);
  one_record(&batch, "r1b x=1", read);
  strbuf_clear(&out);
  trimmer_run(split, &batch, 0, 1, &out, counts);
  snprintf(expected, sizeof(expected),
           "@r1b_1 x=1\tfs:Z:+\tfl:Z:uni12r\tfr:Z:mbtuni-13\ttl:i:12"
           "\ttr:i:13\tsp:Z:1/2\n%s\n+\n", body);
  test_eq_mem(out.s, strlen(expected), expected);
  test_assert(strstr(out.s, "\n@r1b_2 x=1\tfs:Z:+\tfl:Z:uni12r\ttl:i:12"
                            "\ttr:i:0\tsp:Z:2/2\n") != NULL);
  test_eq_size(stats->reads_in, 2);
  test_eq_size(stats->reads_out, 3);
  test_eq_size(stats->split, 1);
  /* (the bases of the input: those between the parts included) */
  test_eq_size(stats->bases_in, strlen(uni12) + strlen(body) +
               strlen(rc13) + strlen(read));
  trimmer_delete(split);
  /* filtered out: the parts analyzed and counted, none written */
  config.chimeras = READS_FILTER;
  split = trimmer_new(&config);
  counter_t *filter_counts = counter_new(sc, NULL);
  strbuf_clear(&out);
  trimmer_run(split, &batch, 0, 1, &out, filter_counts);
  test_eq_size(out.len, 0);
  test_eq_size(counter_reads(filter_counts)->split, 1);
  test_eq_size(counter_reads(filter_counts)->filtered[
                   READ_CATEGORY_UNPLACED_FRAGMENT], 2);
  test_eq_size(counter_reads(filter_counts)->reads_out, 0);
  counter_delete(filter_counts);
  trimmer_delete(split);
  config.chimeras = READS_KEEP;

  /* a primer dimer is not written */
  snprintf(read, sizeof(read), "%s%s", uni12, rc13);
  one_record(&batch, "r2", read);
  strbuf_clear(&out);
  trimmer_run(tr, &batch, 0, 1, &out, counts);
  test_eq_size(out.len, 0);
  test_eq_size(stats->dimers, 1);
  test_eq_size(stats->too_short, 1);
  test_eq_size(stats->reads_in, 3);
  trimmer_delete(tr);

  /* without tags, and with a minimum length */
  config.tags = false;
  config.min_length = strlen(body) + 1;
  tr = trimmer_new(&config);
  snprintf(read, sizeof(read), "%s%s%s", uni12, body, rc13);
  one_record(&batch, "r3", read);
  strbuf_clear(&out);
  trimmer_run(tr, &batch, 0, 1, &out, counts);
  test_eq_size(out.len, 0);
  config.min_length = strlen(body);
  trimmer_delete(tr);
  tr = trimmer_new(&config);
  trimmer_run(tr, &batch, 0, 1, &out, counts);
  snprintf(expected, sizeof(expected), "@r3\n%s\n+\n", body);
  test_eq_mem(out.s, strlen(expected), expected);
  trimmer_delete(tr);

  counter_delete(counts);
  strbuf_free(&out);
  fastq_batch_free(&batch);
  test_categories(sc);
  scheme_delete(sc);
  delete_logger(logger);
}
