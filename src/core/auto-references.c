/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "auto-references.h"
#include "fastq-reader.h"
#include "read-agreement.h"
#include "reads-reader.h"
#include "reference.h"
#include "segments.h"
#include "strutils.h"

/* add to <votes> those of the probes of the read <seq> (length <len>),
   see auto_settings_choose_references(); the probes which do not vote,
   as several references match them, are counted in <ambiguous>, by the
   segment <segment> of the reference found; the votes of the read are
   added to <agreement> and, by the HA or NA subtype <number> of the
   references, to <subtype_reads> (unless NULL) */
static void vote(reference_set_t *refs, const int *segment,
    const int *number, const char *seq, size_t len, size_t *votes,
    size_t *ambiguous, read_agreement_t *agreement,
    subtype_reads_t *subtype_reads) {
  size_t probe_len = reference_set_probe_len(refs);
  if (len < probe_len)
    return;
  size_t room = len - probe_len, last = len;
  size_t read_votes[AUTO_REFERENCE_PROBES], n_read_votes = 0;
  for (size_t j = 0; j < AUTO_REFERENCE_PROBES; j++) {
    size_t offset = room * (2 * j + 1) / (2 * AUTO_REFERENCE_PROBES);
    if (offset == last)
      continue;   /* (a short read: the same probe again) */
    last = offset;
    reference_hit_t hit;
    reference_set_locate_seeded(refs, seq + offset, probe_len, &hit);
    if (!hit.mapped)
      continue;
    if (hit.ambiguous)
      ambiguous[segment[hit.ref_index]]++;
    else {
      votes[hit.ref_index]++;
      read_votes[n_read_votes++] = hit.ref_index;
    }
  }
  read_agreement_add(agreement, segment, read_votes, n_read_votes);
  if (subtype_reads != NULL)
    subtype_reads_add(subtype_reads, segment, number, read_votes,
                      n_read_votes);
}

virus_set_t auto_settings_reference_types(const trimmer_config_t *config,
    const bool *allowed) {
  assert(config != NULL);
  if (config->index == NULL)
    return VIRUS_SET_BOTH;
  const fasta_t *fa = reference_index_fasta(config->index);
  virus_set_t types = 0;
  for (size_t i = 0; i < fa->n_records; i++) {
    if (allowed != NULL && !allowed[i])
      continue;
    const char *description = fa->records[i].description;
    types |= VIRUS_SET_OF(description == NULL ? VIRUS_A :
                          virus_type_of_description(description));
  }
  return types == 0 ? VIRUS_SET_BOTH : types;
}

/* the description of a reference of the segment <s>, for the numbering
   of its type in the messages (NULL if there is none) */
static const char* segment_description(const fasta_t *fa,
    const int *segment, int s) {
  for (size_t i = 0; i < fa->n_records; i++)
    if (segment[i] == s)
      return fa->records[i].description;
  return NULL;
}

/* report the references chosen for <file>, from the <votes> of the
   first <n_reads> of each segment */
static void log_references(const trimmer_config_t *config, const char *file,
    const int *segment, const int *subtype, const size_t *votes,
    const size_t *ambiguous, const bool *allowed, const bool *chosen_refs,
    const size_t *n_reads, Logger *logger) {
  const fasta_t *fa = reference_index_fasta(config->index);
  int common = auto_settings_common_subtype(segment, subtype, votes,
                                            fa->n_records);
  for (int s = 1; s <= SEGMENTS_N; s++) {
    size_t n_refs, total, n_allowed = 0, chosen = SIZE_MAX;
    bool decided = false;
    size_t best = reference_segment_best(segment, votes, fa->n_records, s,
                                         &n_refs, &total);
    if (n_refs < 2)
      continue;
    for (size_t i = 0; i < fa->n_records; i++) {
      if (segment[i] == s && allowed[i]) {
        if (chosen == SIZE_MAX || chosen_refs[i])
          chosen = i;
        decided = decided || chosen_refs[i];
        n_allowed++;
      }
    }
    char name[16];
    segments_name_in(s, segment_description(fa, segment, s), name,
                     sizeof(name));
    for (size_t i = 0; i < fa->n_records; i++)
      if (segment[i] == s)
        lprintf(logger, LOG_DEBUG, "votes of %s for %s: %s %zu\n", name,
                file, fa->records[i].name, votes[i]);
    if (!decided) {
      lprintf(logger, LOG_INFO, "reference of %s for %s: not chosen, too "
              "few probes (%zu) in the first %zu reads (%zu more match "
              "several references): all %zu are used\n", name, file, total,
              n_reads[s], ambiguous[s], n_refs);
      continue;
    }
    /* how it was chosen: by the votes of its subtype in this segment,
       or as the clear segments */
    int lead = -1;
    size_t lead_votes = 0, of_segment;
    bool clear = false;
    reference_segment_choice(segment, subtype, votes, fa->n_records, s,
                             &lead, &lead_votes, &of_segment, &clear);
    const char *how = "";
    char subtype_votes[128] = "";
    if (lead >= 0 && lead_votes > votes[chosen])
      snprintf(subtype_votes, sizeof(subtype_votes),
               ", %zu for its subtype", lead_votes);
    if (!clear) {
      if (common >= 0 && subtype[chosen] == common)
        how = votes[best] < AUTO_REFERENCE_MIN_VOTES ?
              "; too few probes: the subtype of the clear segments" :
              "; no clear lead: the subtype of the clear segments";
      else
        how = "; about as close to other references";
    }
    char others[64] = "";
    if (n_allowed > 1)
      snprintf(others, sizeof(others), "; kept with %zu as close",
               n_allowed - 1);
    lprintf(logger, LOG_INFO, "reference of %s for %s: %s (%zu of %zu "
            "probes of the first %zu reads%s; %zu more match several "
            "references)%s%s\n", name, file, fa->records[chosen].name,
            votes[chosen], total, n_reads[s], subtype_votes, ambiguous[s],
            how, others);
  }
}

/*
   The type of the sample from the votes: the type of the references in
   which the probes were located, when it has at least
   AUTO_VIRUS_SHARE of the votes; both types otherwise (a sample of
   both, or too few votes to tell), so that the primers of both are
   searched when it is not clear which one it is.
*/
static virus_set_t votes_virus(const fasta_t *fa, const size_t *votes,
    size_t n) {
  size_t by_type[VIRUS_N_TYPES] = {0}, total = 0;
  for (size_t i = 0; i < n; i++) {
    if (votes[i] == 0)
      continue;
    const char *description = fa->records[i].description;
    virus_type_t type = description == NULL ? VIRUS_A :
                        virus_type_of_description(description);
    by_type[type] += votes[i];
    total += votes[i];
  }
  if (total == 0)
    return VIRUS_SET_BOTH;
  for (int type = 0; type < VIRUS_N_TYPES; type++)
    if ((double)by_type[type] >= AUTO_VIRUS_SHARE * (double)total)
      return VIRUS_SET_OF((virus_type_t)type);
  return VIRUS_SET_BOTH;
}

bool* auto_settings_choose_references(const trimmer_config_t *config,
    const char *file, virus_set_t *types, subtype_reads_t *subtype_reads,
    bool **chosen, Logger *logger) {
  assert(config != NULL);
  assert(file != NULL);
  /* the types of all the references, until the votes say which one the
     sample is */
  if (types != NULL)
    *types = auto_settings_reference_types(config, NULL);
  subtype_reads_t of_subtypes;
  subtype_reads_clear(&of_subtypes);
  if (subtype_reads != NULL)
    *subtype_reads = of_subtypes;
  if (chosen != NULL)
    *chosen = NULL;
  if (config->index == NULL)
    return NULL;
  const fasta_t *fa = reference_index_fasta(config->index);
  size_t n_refs = fa->n_records;
  /* a segment with several references is needed for a choice */
  size_t per_segment[SEGMENTS_N + 1] = {0};
  bool several = false;
  int *segment, *subtype;
  XMALLOC(segment, sizeof(int) * (n_refs > 0 ? n_refs : 1));
  XMALLOC(subtype, sizeof(int) * (n_refs > 0 ? n_refs : 1));
  for (size_t i = 0; i < n_refs; i++) {
    subtype[i] = reference_index_subtype(config->index, i);
    segment[i] = reference_index_segment(config->index, i);
    if (segment[i] > 0 && ++per_segment[segment[i]] > 1)
      several = true;
  }
  if (!several) {
    free(segment);
    free(subtype);
    return NULL;
  }
  reference_set_t *refs = reference_set_new(config->index, config->probe_len,
      config->probe_error_rate);
  size_t *votes, ambiguous[SEGMENTS_N + 1] = {0};
  bool *allowed, *chosen_refs;
  XCALLOC(votes, n_refs, sizeof(size_t));
  XMALLOC(allowed, sizeof(bool) * n_refs);
  XMALLOC(chosen_refs, sizeof(bool) * n_refs);
  read_agreement_t agreement;
  read_agreement_init(&agreement, n_refs);
  int *number = subtype_reads_numbers(fa, segment);
  of_subtypes.samples = 1;
  reads_reader_t *reader = reads_reader_new(file, logger);
  fastq_batch_t batch;
  fastq_batch_init(&batch);
  /* the first reads; then, if a segment has no clear lead, more reads
     for the segments without one: the clear segments keep the votes of
     the first reads (in <first>) */
  size_t n = 0, *first = NULL, first_ambiguous[SEGMENTS_N + 1];
  size_t first_n = 0;
  bool clear[SEGMENTS_N + 1];
  const size_t stages[] = {AUTO_REFERENCE_READS, AUTO_REFERENCE_MORE_READS};
  for (size_t stage = 0; stage < 2; stage++) {
    size_t got = 0;
    while (n < stages[stage] &&
           (got = reads_reader_read_batch(reader, &batch,
                                          stages[stage] - n)) > 0) {
      for (size_t i = 0; i < got; i++) {
        const fastq_record_t *rec = batch.records + i;
        /* (the reads of each subtype: in the first reads only) */
        vote(refs, segment, number, batch.data.s + rec->seq_from,
             rec->seq_len, votes, ambiguous, &agreement,
             stage == 0 ? &of_subtypes : NULL);
      }
      n += got;
    }
    /* every segment clear, or no more reads */
    if (stage > 0 || n < stages[stage] ||
        auto_settings_clear_segments(segment, subtype, votes, n_refs,
                                     clear) == 0)
      break;
    XMALLOC(first, sizeof(size_t) * n_refs);
    memcpy(first, votes, sizeof(size_t) * n_refs);
    memcpy(first_ambiguous, ambiguous, sizeof(first_ambiguous));
    first_n = n;
  }
  fastq_batch_free(&batch);
  reads_reader_delete(reader);
  reference_set_delete(refs);
  /* the votes the choice is made from, and the reads they come from, by
     segment */
  size_t *decision, segment_reads[SEGMENTS_N + 1];
  XMALLOC(decision, sizeof(size_t) * n_refs);
  memcpy(decision, votes, sizeof(size_t) * n_refs);
  for (int s = 0; s <= SEGMENTS_N; s++)
    segment_reads[s] = n;
  if (first != NULL) {
    auto_settings_keep_clear_votes(segment, n_refs, clear, first, decision);
    for (int s = 1; s <= SEGMENTS_N; s++) {
      if (clear[s]) {
        ambiguous[s] = first_ambiguous[s];
        segment_reads[s] = first_n;
      }
    }
    free(first);
  }
  auto_settings_decide_chosen(segment, subtype, decision, n_refs, allowed,
                              chosen_refs);
  if (types != NULL)
    *types = votes_virus(fa, votes, n_refs);
  log_references(config, file, segment, subtype, decision, ambiguous,
                 allowed, chosen_refs, segment_reads, logger);
  free(decision);
  read_agreement_log(&agreement, fa, segment, votes, file, logger);
  read_agreement_free(&agreement);
  subtype_reads_log(&of_subtypes, file, logger);
  if (subtype_reads != NULL)
    *subtype_reads = of_subtypes;
  free(number);
  /* (nothing to restrict without a reference chosen; with one, the
     references are restricted even if every one of them is kept, so
     that the reports name the chosen one) */
  bool any = false;
  for (size_t i = 0; i < n_refs; i++)
    if (chosen_refs[i])
      any = true;
  free(votes);
  free(segment);
  free(subtype);
  if (!any) {
    free(allowed);
    free(chosen_refs);
    return NULL;
  }
  if (chosen != NULL)
    *chosen = chosen_refs;
  else
    free(chosen_refs);
  return allowed;
}
