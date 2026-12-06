/* (c) 2026 Giorgio Gonnella */

#include <stdbool.h>
#include <stdio.h>
#include "json-parameters.h"
#include "platform-check.h"
#include "scheme-choice-text.h"
#include "segments.h"
#include "strutils.h"
#include "virus.h"

/* a member whose value is a segment (1 to 8), or null if 0 (all) */
static void segment_member(json_writer_t *w, const char *name,
    int segment) {
  json_member(w, name);
  if (segment == 0)
    fputs("null", w->f);
  else
    fprintf(w->f, "%d", segment);
}

/* the choice of the scheme (-s auto): null if the scheme was given */
static void write_scheme_choice(json_writer_t *w, const report_t *r) {
  FILE *f = w->f;
  const scheme_choice_t *c = r->scheme_choice;
  json_member(w, "choice");
  if (c == NULL) {
    fputs("null", f);
    return;
  }
  if (c->pending) {
    fputs("{\"mode\": \"auto\", \"outcome\": null}", f);
    return;
  }
  json_open_block(w, '{');
  json_member(w, "mode");
  fputs("\"auto\"", f);
  json_member(w, "outcome");
  fputs_json_string(scheme_choice_outcome_name(c->outcome), f);
  json_member(w, "influenza_a_scheme");
  fputs_json_string(c->chosen, f);
  json_count_member(w, "reads", c->n_reads);
  json_member(w, "file");
  fputs_json_string(c->file, f);
  for (size_t e = 0; e < 2; e++) {
    const scheme_end_counts_t *end = c->ends + e;
    json_member(w, report_end_name(e));
    fprintf(f, "{\"state\": ");
    fputs_json_string(scheme_choice_end_state_name(end->state), f);
    fprintf(f, ", \"read_ends_with_terminus\": %zu, \"tails\": {",
            end->termini);
    for (size_t t = 0; t < end->n_tails; t++)
      fprintf(f, "%s\"%.*s\": %zu", t == 0 ? "" : ", ",
              (int)end->tail_len[t], end->tail[t], end->count[t]);
    fputs("}}", f);
  }
  json_close_block(w, '}', false);
}

/* the check of the platform against the reads (platform-check.h): null
   if not done */
static void write_platform_check(json_writer_t *w, const report_t *r) {
  FILE *f = w->f;
  const platform_check_t *c = r->platform_check;
  json_member(w, "platform_check");
  if (c == NULL) {
    fputs("null", f);
    return;
  }
  json_open_block(w, '{');
  json_member(w, "given");
  fputs(c->automatic ? "\"auto\"" : c->illumina ? "\"illumina\"" :
        "\"nanopore\"", f);
  json_member(w, "stop_if_contradicted");
  fputs(c->stop && !c->automatic ? "true" : "false", f);
  json_member(w, "reads_look");
  const char *look = platform_reads_name(c->reads);
  if (look == NULL)
    fputs("null", f);
  else
    fputs_json_string(look, f);
  json_member(w, "mismatch");
  fputs(c->mismatch ? "true" : "false", f);
  if (c->pending) {
    fputs(", \"reads\": null, \"longest\": null, \"share_at_longest\": "
          "null, \"share_long_reads\": null, \"file\": null", f);
  } else {
    const platform_lengths_t *l = &c->lengths;
    double n = l->n_reads > 0 ? (double)l->n_reads : 1.0;
    json_count_member(w, "reads", l->n_reads);
    json_count_member(w, "longest", l->longest);
    json_member(w, "share_at_longest");
    fprintf(f, "%.4f", (double)l->at_longest / n);
    json_member(w, "share_long_reads");
    fprintf(f, "%.4f", (double)l->long_reads / n);
    json_member(w, "file");
    fputs_json_string(c->file, f);
  }
  json_close_block(w, '}', false);
}

/* the parameters of the run */
void json_parameters_write(json_writer_t *w, const report_t *r) {
  FILE *f = w->f;
  const options_t *o = r->options;
  json_member(w, "scheme");
  json_open_block(w, '{');
  json_member(w, "name");
  fputs_json_string(r->scheme->name, f);
  for (size_t e = 0; e < COUNTER_N_ENDS; e++) {
    const primer_t *p = e == COUNTER_LEFT ? r->scheme->left :
                        r->scheme->right;
    size_t n = e == COUNTER_LEFT ? r->scheme->n_left : r->scheme->n_right;
    json_member(w, report_end_name(e));
    fputc('[', f);
    bool first = true;
    for (size_t v = 0; v < n; v++) {
      json_sep(f, &first);
      fputs_json_string(p[v].name, f);
    }
    fputc(']', f);
  }
  write_scheme_choice(w, r);
  json_close_block(w, '}', false);
  json_member(w, "trim_policy");
  fputs(o->policy == TRIM_PRIMER ? "\"primer\"" : "\"terminus\"", f);
  json_member(w, "references");
  if (r->references == NULL)
    fputs("null", f);
  else {
    json_open_block(w, '{');
    json_member(w, "file");
    fputs_json_string(o->references, f);
    json_member(w, "sequences");
    json_open_block(w, '[');
    for (size_t i = 0; i < r->references->n_records; i++) {
      json_member(w, NULL);
      fputs("{\"name\": ", f);
      fputs_json_string(r->references->records[i].name, f);
      const char *description = r->references->records[i].description;
      int segment = segments_of_description(description);
      fprintf(f, ", \"length\": %zu, \"virus\": \"%s\", \"segment\": ",
              r->references->records[i].seq_len,
              virus_type_name(virus_type_of_description(description)));
      if (segment == 0)
        fputs("null, \"gene\": null}", f);
      else
        /* (the number of the segment in the type of the reference) */
        fprintf(f, "%d, \"gene\": \"%s\"}",
                segments_number(segment,
                    virus_type_of_description(description)),
                segments_gene(segment));
    }
    json_close_block(w, ']', false);
    json_close_block(w, '}', false);
  }
  json_member(w, "settings");
  json_open_block(w, '{');
  json_member(w, "max_errors");
  const report_setting_t *s = r->max_errors;
  if (s == NULL || !s->automatic)
    fprintf(f, "{\"mode\": \"fixed\", \"value\": %g}",
            s == NULL ? o->max_errors : s->value);
  else if (s->pending)
    fputs("{\"mode\": \"auto\", \"value\": null, \"error_rate\": null, "
          "\"reads\": null, \"file\": null}", f);
  else {
    fprintf(f, "{\"mode\": \"auto\", \"value\": %g, \"error_rate\": %.4f, "
            "\"reads\": %zu, \"file\": ", s->value, s->measured,
            s->n_reads);
    fputs_json_string(s->file, f);
    fputc('}', f);
  }
  json_member(w, "platform");
  fputs(o->illumina ? "\"illumina\"" : "\"nanopore\"", f);
  write_platform_check(w, r);
  json_count_member(w, "window", (size_t)o->window);
  json_count_member(w, "min_length", o->min_length);
  json_count_member(w, "probe_length", o->probe_len);
  json_member(w, "probe_errors");
  fprintf(f, "%g", o->probe_error_rate);
  json_count_member(w, "terminal_window", (size_t)o->terminal_window);
  json_member(w, "exhaustive_search");
  fputs(o->exhaustive_search ? "true" : "false", f);
  segment_member(w, "segment", o->segment);
  segment_member(w, "report_segment", o->report_segment);
  json_member(w, "tags");
  fputs(o->tags ? "true" : "false", f);
  json_member(w, "chimeras");
  fprintf(f, "\"%s\"", reads_action_name(o->chimeras));
  json_member(w, "deletions");
  fprintf(f, "\"%s\"", reads_action_name(o->deletions));
  json_member(w, "unplaced");
  fprintf(f, "\"%s\"", unplaced_action_name(o->unplaced));
  json_member(w, "by_category");
  fputs(o->by_category ? "true" : "false", f);
  json_count_member(w, "threads", o->threads);
  json_count_member(w, "compress_level", (size_t)o->compress_level);
  json_close_block(w, '}', false);
}
