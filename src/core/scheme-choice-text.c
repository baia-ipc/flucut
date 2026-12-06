/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "scheme-choice-text.h"

static const char *const end_name[2] = {"left", "right"};

const char* scheme_choice_outcome_name(scheme_choice_outcome_t outcome) {
  switch (outcome) {
    case SCHEME_CHOICE_CHOSEN:
      return "chosen";
    case SCHEME_CHOICE_UNTAILED:
      return "untailed";
    case SCHEME_CHOICE_AMBIGUOUS:
      return "ambiguous";
    case SCHEME_CHOICE_NOT_FOUND:
      return "not_found";
    default:
      return "no_scheme";
  }
}

const char* scheme_choice_end_state_name(scheme_end_state_t state) {
  switch (state) {
    case SCHEME_END_FEW:
      return "few";
    case SCHEME_END_UNTAILED:
      return "untailed";
    case SCHEME_END_TAILED:
      return "tailed";
    default:
      return "ambiguous";
  }
}

const char* scheme_choice_outcome_text(scheme_choice_outcome_t outcome) {
  switch (outcome) {
    case SCHEME_CHOICE_CHOSEN:
      return "chosen by the tails in front of the conserved termini";
    case SCHEME_CHOICE_UNTAILED:
      return "no tail in front of the conserved termini: the default is "
             "used";
    case SCHEME_CHOICE_AMBIGUOUS:
      return "two tails at an end, so no single scheme fits: the default "
             "is used";
    case SCHEME_CHOICE_NOT_FOUND:
      return "too few read ends with a conserved terminus: the default is "
             "used";
    default:
      return "no built-in scheme has the tails found: the default is used";
  }
}

void scheme_choice_end_text(const scheme_choice_t *self, size_t e,
    char *buf, size_t size) {
  assert(self != NULL);
  assert(e < 2);
  const scheme_end_counts_t *end = self->ends + e;
  size_t lead = end->lead, second = end->second;
  int lead_len = lead == SCHEME_CHOICE_NO_TAIL ? 0 :
                 (int)end->tail_len[lead];
  int second_len = second == SCHEME_CHOICE_NO_TAIL ? 0 :
                   (int)end->tail_len[second];
  const char *lead_tail = lead == SCHEME_CHOICE_NO_TAIL ? "" :
                          end->tail[lead];
  const char *second_tail = second == SCHEME_CHOICE_NO_TAIL ? "" :
                            end->tail[second];
  size_t lead_n = lead == SCHEME_CHOICE_NO_TAIL ? 0 : end->count[lead];
  size_t second_n = second == SCHEME_CHOICE_NO_TAIL ? 0 :
                    end->count[second];
  switch (end->state) {
    case SCHEME_END_FEW:
      snprintf(buf, size, "%s end: %zu read ends with the terminus, too "
               "few", end_name[e], end->termini);
      break;
    case SCHEME_END_UNTAILED:
      if (lead_n == 0)
        snprintf(buf, size, "%s end: no tail in %zu read ends with the "
                 "terminus", end_name[e], end->termini);
      else
        snprintf(buf, size, "%s end: no tail (the most frequent, %.*s, in "
                 "%zu of %zu read ends with the terminus)", end_name[e],
                 lead_len, lead_tail, lead_n, end->termini);
      break;
    case SCHEME_END_TAILED:
      snprintf(buf, size, "%s end: tail %.*s in %zu of %zu read ends with "
               "the terminus (next: %.*s, %zu)", end_name[e], lead_len,
               lead_tail, lead_n, end->termini, second_len, second_tail,
               second_n);
      break;
    default:
      snprintf(buf, size, "%s end: two tails, %.*s in %zu and %.*s in %zu "
               "of %zu read ends with the terminus", end_name[e], lead_len,
               lead_tail, lead_n, second_len, second_tail, second_n,
               end->termini);
  }
}
