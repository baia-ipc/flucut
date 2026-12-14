/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "alloc.h"
#include "amplicon.h"
#include "chimera.h"
#include "counter.h"
#include "counter-add.h"
#include "fastq-reader.h"
#include "fastq-writer.h"
#include "lengths.h"
#include "logger.h"
#include "read-cover.h"
#include "reference.h"
#include "sam-tags.h"
#include "scheme.h"
#include "strbuf.h"
#include "trimmer.h"

struct trimmer_t {
  const trimmer_config_t *config;
  amplicon_analyzer_t *analyzer;
  chimera_finder_t *chimera;  /* NULL: the reads are not split */
  reference_set_t *refs;
  adapters_t *adapters;
  strbuf_t title;
  /* the cleavage site of the HA reference chosen for the sample being
     trimmed, which the reads are compared with
     (NULL: not read), set by trimmer_restrict_references() */
  const cleavage_reference_t *cleavage;
  /* the anchors of the markers of the sample being trimmed, one per
     marker (NULL where the sample has none), set by
     trimmer_restrict_references() */
  const marker_reference_t *markers[MARKER_N_MARKERS];
};

trimmer_t* trimmer_new(const trimmer_config_t *config) {
  assert(config != NULL);
  assert(config->scheme != NULL);
  trimmer_t *self;
  XMALLOC(self, sizeof(trimmer_t));
  self->config = config;
  self->analyzer = amplicon_analyzer_new(config->scheme, config->max_errors,
                                         config->policy, config->window);
  amplicon_analyzer_set_keep(self->analyzer, config->keep);
  self->chimera = config->chimeras != READS_KEEP ?
      chimera_finder_new(config->scheme, config->max_errors,
                         config->window) : NULL;
  /* every reference allowed until a sample restricts them */
  self->cleavage = cleavage_anchors_chosen(config->cleavage, NULL, NULL);
  if (config->read_markers)
    marker_anchors_chosen(config->markers, NULL, NULL, NULL, self->markers);
  self->refs = NULL;
  if (config->references != NULL) {
    assert(config->index != NULL);
    self->refs = reference_set_new(config->index, config->probe_len,
                                   config->probe_error_rate);
    reference_set_set_exhaustive(self->refs, config->exhaustive);
    reference_set_set_seeds_only(self->refs, config->seeds_only);
    reference_set_restrict_segment(self->refs, config->segment);
    amplicon_analyzer_use_references(self->analyzer, self->refs,
                                     config->terminal_window);
    if (self->chimera != NULL)
      chimera_finder_use_references(self->chimera, self->refs);
  }
  self->adapters = NULL;
  if (config->adapters != NULL) {
    self->adapters = adapters_new(config->adapters, config->window, NULL);
    amplicon_analyzer_use_adapters(self->analyzer, self->adapters);
  }
  strbuf_init(&self->title);
  return self;
}

void trimmer_restrict_virus(trimmer_t *self, virus_set_t types) {
  amplicon_analyzer_restrict_virus(self->analyzer, types);
  if (self->chimera != NULL)
    chimera_finder_restrict_virus(self->chimera, types);
}

void trimmer_locate_by_kmers_only(trimmer_t *self, bool on) {
  if (self->refs != NULL)
    reference_set_set_seeds_only(self->refs, self->config->seeds_only || on);
}

void trimmer_restrict_references(trimmer_t *self,
    const reference_selection_t *selection) {
  const bool *allowed = reference_selection_allowed(selection);
  const bool *chosen = reference_selection_chosen(selection);
  amplicon_analyzer_restrict_references(self->analyzer, selection);
  self->cleavage = cleavage_anchors_chosen(self->config->cleavage, allowed,
                                           chosen);
  if (self->config->read_markers)
    marker_anchors_chosen(self->config->markers, allowed, chosen,
                          reference_selection_votes(selection),
                          self->markers);
}

void trimmer_delete(trimmer_t *self) {
  if (self == NULL)
    return;
  amplicon_analyzer_delete(self->analyzer);
  chimera_finder_delete(self->chimera);
  reference_set_delete(self->refs);
  adapters_delete(self->adapters);
  strbuf_free(&self->title);
  free(self);
}

static const char *origin_names[] = {"unknown", "terminal", "internal"};

/* append the tags of a primer found at an end (<l>: 'l', 'r', or 'f'
   for a primer of the left end facing the layout at its right end): the
   primer <name>, the origin <origin> and the location <ref> of its probe
   */
static void append_primer_tags(trimmer_t *self, char l, const char *name,
    end_origin_t origin, const reference_hit_t *ref) {
  strbuf_t *t = &self->title;
  char tag[3] = {'f', l, '\0'};
  sam_tag_append_string(t, tag, name, strlen(name));
  if (self->refs == NULL)
    return;
  tag[0] = 'o';
  const char *origin_name = origin_names[origin];
  sam_tag_append_string(t, tag, origin_name, strlen(origin_name));
  if (!ref->mapped)
    return;
  tag[0] = 'm';
  sam_tag_start(t, tag, 'Z');
  strbuf_append_str(t,
      self->config->references->records[ref->ref_index].name);
  strbuf_append_char(t, ':');
  strbuf_append_long(t, ref->ref_start + 1);
  strbuf_append_char(t, ':');
  strbuf_append_char(t, ref->reverse ? '-' : '+');
}

/* append the tags of an end (<l>: 'l' or 'r'; <primers>: the primers of
   that end of the scheme); its location is that of its probe or, if its
   origin was found from inside the read, that position (end-origin.h) */
static void append_end_tags(trimmer_t *self, const amplicon_end_t *end,
    char l, const primer_t *primers) {
  if (end->found)
    append_primer_tags(self, l, primers[end->variant].name, end->origin,
                       end->ref.mapped || end->origin == ORIGIN_UNKNOWN ?
                       &end->ref : &end->inner);
}

/* append the title of a read to <t>, its name (the first word)
   followed by _<part> (<part> > 0: a part of a split read) and by
   _j<flank> (<flank> > 0: a flank of a read cut at its junction) */
static void append_title(strbuf_t *t, const char *title, size_t title_len,
    size_t part, size_t flank) {
  size_t name_len = 0;
  while (name_len < title_len && title[name_len] != ' ' &&
         title[name_len] != '\t')
    name_len++;
  strbuf_append(t, title, name_len);
  if (part > 0) {
    strbuf_append_char(t, '_');
    strbuf_append_long(t, (long)part);
  }
  if (flank > 0) {
    strbuf_append_str(t, "_j");
    strbuf_append_long(t, (long)flank);
  }
  strbuf_append(t, title + name_len, title_len - name_len);
}

/* the title of the record written for a read, or for the part <part>
   (from 1) of the <n_parts> parts of a split read, of length <len>: its
   title, then the tags; <category>: of the read (READ_CATEGORY_*);
   <flank>: the piece (from 1) of the <n_flanks> pieces of a read cut at
   its junction (and at the short deletions next to it), else 0 */
static void make_title(trimmer_t *self, const char *title, size_t title_len,
    const amplicon_t *a, size_t category, size_t len, size_t part,
    size_t n_parts, size_t flank, size_t n_flanks) {
  strbuf_t *t = &self->title;
  strbuf_clear(t);
  append_title(t, title, title_len, n_parts > 1 ? part : 0, flank);
  if (!self->config->tags)
    return;
  const char *strand = a->strand == STRAND_PLUS ? "+" :
                       a->strand == STRAND_MINUS ? "-" : ".";
  sam_tag_append_string(t, "fs", strand, 1);
  append_end_tags(self, &a->left, 'l', self->config->scheme->left);
  append_end_tags(self, &a->right, 'r', self->config->scheme->right);
  if (a->facing.found)
    append_primer_tags(self, 'f',
                       self->config->scheme->left[a->facing.variant].name,
                       a->facing.origin, &a->facing.ref);
  if (self->refs != NULL) {
    const char *name = read_category_name(category);
    sam_tag_append_string(t, "ct", name, strlen(name));
  }
  sam_tag_append_int(t, "tl", a->keep_from);
  sam_tag_append_int(t, "tr", (long)len - 1 - a->keep_to);
  if (a->n_internal > 0)
    sam_tag_append_int(t, "ni", (long)a->n_internal);
  if (a->adapter_start.found) {
    const char *kit = adapters_kit_name(a->adapter_start.kit);
    sam_tag_append_string(t, "a5", kit, strlen(kit));
  }
  if (a->adapter_end.found) {
    const char *kit = adapters_kit_name(a->adapter_end.kit);
    sam_tag_append_string(t, "a3", kit, strlen(kit));
  }
  if (n_parts > 1) {
    sam_tag_start(t, "sp", 'Z');
    strbuf_append_long(t, (long)part);
    strbuf_append_char(t, '/');
    strbuf_append_long(t, (long)n_parts);
  }
  if (flank > 0) {
    sam_tag_start(t, "jf", 'Z');
    strbuf_append_long(t, (long)flank);
    strbuf_append_char(t, '/');
    strbuf_append_long(t, (long)n_flanks);
  }
}

/* the bounds of the pieces of the kept part of the read <a> cut at its
   junction <cut> and at the short deletions next to it, in the order of
   the read: the first base of each piece, then the base after the last
   one, into <bounds>; their number */
static size_t piece_bounds(const amplicon_t *a, long cut, long *bounds) {
  /* the cut points in increasing order (few: an insertion sort) */
  long points[FLANK_DELETIONS_MAX_CUTS + 1];
  size_t n_points = 0;
  points[n_points++] = cut;
  for (size_t i = 0; i < a->n_flank_cuts; i++) {
    size_t j = n_points++;
    while (j > 0 && points[j - 1] > a->flank_cuts[i]) {
      points[j] = points[j - 1];
      j--;
    }
    points[j] = a->flank_cuts[i];
  }
  /* those inside the kept part, each once */
  size_t n = 0;
  bounds[n++] = a->keep_from;
  for (size_t i = 0; i < n_points; i++)
    if (points[i] > bounds[n - 1] && points[i] <= a->keep_to)
      bounds[n++] = points[i];
  bounds[n++] = a->keep_to + 1;
  return n;
}

/* analyze, count and write the bases <from> to <to> of the read <rec>
   of <batch>, the part <part> (from 1) of <n_parts>; the record is
   appended to the buffer of <out> of its category, or to the only one
   (see trimmer_n_outputs()) */
/*
   Read the cleavage site of the haemagglutinin out of a read
   (cleavage-site.h). Which reads are read differs between the
   platforms, because what reaches the site differs:

   - reads of whole amplicons (Nanopore) reach the site only when they
     are 5' terminal reads, as the internally primed ones begin just after
     it and the genomes with an internal deletion have removed it; they
     are located on a reference, so only those on an HA reference of
     the sample are searched, each with the anchor of the HA reference
     it lies on (that of the sample's reference where its own has none);
   - a read of a fragment (Illumina) which covers the site carries no
     primer, so it has no category and is not located at all: every read
     is searched with the anchor of the sample's reference, and the
     anchor itself says which ones cover the site.

   Every read is compared with the site of the HA reference chosen for
   the sample, whichever reference it lies on.
*/
static void read_cleavage_site(trimmer_t *self, const char *seq, size_t len,
    const read_cover_t *cover, size_t category, counter_t *counts) {
  if (self->cleavage == NULL)
    return;
  const cleavage_reference_t *site = self->cleavage;
  if (!self->config->illumina) {
    if (!cover->located || category != READ_CATEGORY_TERMINAL_5P)
      return;
    site = cleavage_anchors_of_read(self->config->cleavage, self->cleavage,
                                    (long)cover->ref);
    if (site == NULL)
      return;
  }
  counter_set_cleavage_reference(counts, self->cleavage->aa,
                                 self->cleavage->fusion);
  counter_add_cleavage_searched(counts);
  /* one search of the anchor per read; the site and the control
     windows are then read from either side of the match */
  anchor_hit_t hit;
  if (!anchor_find(&site->anchor, seq, len,
                   self->config->probe_error_rate, &hit))
    return;
  char window[CLEAVAGE_SITE_NT + 1];
  /* a fragment read is searched whole, and the bases of another gene
     can be near enough to the anchor to be found: only a read whose
     bases at the anchor code for the fusion peptide is counted */
  bool fusion = anchor_bases_at(&hit, seq, len, CLEAVAGE_ANCHOR_NT, window);
  if (self->config->illumina &&
      !(fusion && anchor_window_codes_for(window, CLEAVAGE_ANCHOR_NT,
                                          CLEAVAGE_FUSION_PEPTIDE)))
    return;
  if (fusion)
    counter_add_cleavage_fusion(counts, window);
  if (anchor_bases_before(&hit, seq, len, CLEAVAGE_SITE_NT, window))
    counter_add_cleavage(counts, window);
  for (size_t i = 0; i < CLEAVAGE_N_CONTROLS; i++)
    if (anchor_bases_after(&hit, seq, len, i * CLEAVAGE_SITE_NT,
                           CLEAVAGE_SITE_NT, window))
      counter_add_cleavage_control(counts, i, window);
}

/* analyze, count and write a part of a read (the whole read, or one of
   its amplicons); <write>: false for a part of a read with several
   amplicons filtered out, which is counted as such */
static void trim_part(trimmer_t *self, const fastq_batch_t *batch,
    const fastq_record_t *rec, long from, long to, size_t part,
    size_t n_parts, bool write, strbuf_t *out, counter_t *counts) {
  const char *data = batch->data.s;
  const char *seq = data + rec->seq_from + from;
  size_t len = (size_t)(to - from + 1);
  const amplicon_t *a = amplicon_analyzer_run(self->analyzer, seq, len);
  read_cover_t cover;
  read_cover_locate(self->config->references, self->refs, a, &cover);
  size_t category = read_cover_category(&cover);
  counter_add_located_read(counts, a, len, &cover);
  read_cleavage_site(self, seq, len, &cover, category, counts);
  /* the markers of the segment of the read: only a read located on a
     segment is searched, and only for the markers of that segment. A
     read placed on no segment (a fragment of a divergent strain, of
     another virus, or not influenza) is not searched: nothing says which
     markers it could carry, and searching all of them in both
     orientations was most of the cost of a fragment run (see
     marker-read.h).
     A read gives only the markers which lie whole on
     a stretch where it follows its reference: between the cuts of an
     internal deletion, and clear of a primer which matched inside it,
     whose bases are the primer and not the template. A read with an
     internal deletion whose junction was not located gives none, as
     which of its bases belong together is then not known */
  long cuts[1 + FLANK_DELETIONS_MAX_CUTS];
  marker_span_t blocked[AMPLICON_MAX_INTERNAL + 2];
  marker_span_t covered[2];
  marker_breaks_t breaks = {cuts, 0, blocked, 0, covered, 0, a->keep_from};
  bool discarded = !write || (self->config->filtered != NULL &&
                              self->config->filtered[category]);
  bool readable = self->config->read_markers && !discarded &&
                  cover.located &&
                  (category != READ_CATEGORY_DELETION || a->junction.found);
  if (readable) {
    if (category == READ_CATEGORY_DELETION) {
      cuts[breaks.n_cuts++] = a->junction_at;
      for (size_t i = 0; i < a->n_flank_cuts; i++)
        cuts[breaks.n_cuts++] = a->flank_cuts[i];
    }
    for (size_t i = 0; i < a->n_internal; i++) {
      blocked[breaks.n_blocked].from = a->internal[i].start;
      blocked[breaks.n_blocked].to = a->internal[i].end;
      breaks.n_blocked++;
    }
    /* the bases outside the part kept are the ones flucut removes
       because they are not the template: the whole primer at an
       internally primed end, the flanks and the adapters. A window
       which reads them reads the primer, and the AAA of the conserved
       terminus gives a lysine at every marker beside an internal
       priming site */
    if (a->keep_from > 0)
      blocked[breaks.n_blocked++] = (marker_span_t){0, a->keep_from - 1};
    if (a->keep_to + 1 < (long)len)
      blocked[breaks.n_blocked++] =
          (marker_span_t){a->keep_to + 1, (long)len - 1};
    /* the stretches of the reference the read covers: a marker whose
       anchor lies outside them matched where the read does not reach */
    if (cover.located) {
      if (cover.cover == COVER_DELETION) {
        covered[breaks.n_covered++] =
            (marker_span_t){cover.from, cover.left_to - 1};
        covered[breaks.n_covered++] =
            (marker_span_t){cover.right_from, cover.to - 1};
      } else {
        covered[breaks.n_covered++] =
            (marker_span_t){cover.from, cover.to - 1};
      }
    }
    counter_add_markers(counts, self->config->markers, self->markers,
                        cover.located ? (long)cover.ref : -1, &breaks,
                        seq, len, self->config->probe_error_rate);
  }
  if (discarded) {
    counter_add_filtered(counts, category);
    return;
  }
  size_t kept = amplicon_kept_length(a);
  if (kept == 0 || kept < self->config->min_length) {
    counter_add_too_short(counts);
    return;
  }
  if (self->config->by_category)
    out += category;
  const char *qual = data + rec->qual_from + from;
  long cut = self->config->deletions == READS_CUT &&
      category == READ_CATEGORY_DELETION ? amplicon_junction_cut(a) : -1;
  if (cut < 0) {
    make_title(self, data + rec->title_from, rec->title_len, a, category,
               len, part, n_parts, 0, 0);
    fastq_writer_record(out, self->title.s, self->title.len,
                        seq + a->keep_from, qual + a->keep_from, kept);
    counter_add_written(counts, kept, category, rec->qual_missing ? NULL :
                        qual + a->keep_from);
    return;
  }
  /* the pieces of the kept part, in the order of the read: its two
     flanks, cut at the junction, and cut again at the short deletions
     next to it */
  counter_add_cut(counts);
  long bounds[FLANK_DELETIONS_MAX_CUTS + 3];
  size_t n_flanks = piece_bounds(a, cut, bounds) - 1;
  if (n_flanks > 2)
    counter_add_cut_again(counts);
  for (size_t flank = 1; flank <= n_flanks; flank++) {
    long flank_from = bounds[flank - 1];
    size_t flank_len = (size_t)(bounds[flank] - flank_from);
    if (flank_len < self->config->min_length) {
      counter_add_too_short(counts);
      continue;
    }
    make_title(self, data + rec->title_from, rec->title_len, a, category,
               len, part, n_parts, flank, n_flanks);
    fastq_writer_record(out, self->title.s, self->title.len,
                        seq + flank_from, qual + flank_from, flank_len);
    counter_add_written(counts, flank_len, category,
                        rec->qual_missing ? NULL : qual + flank_from);
  }
}

void trimmer_run(trimmer_t *self, const fastq_batch_t *batch, size_t from,
    size_t to, strbuf_t *out, counter_t *counts) {
  assert(to <= batch->n_records);
  const char *data = batch->data.s;
  for (size_t i = from; i < to; i++) {
    const fastq_record_t *rec = batch->records + i;
    /* (the title of the first read of the range is read for the metadata
       of the run) */
    counter_add_input(counts, rec->seq_len, rec->qual_missing ? NULL :
                      data + rec->qual_from,
                      i == from ? data + rec->title_from : NULL,
                      rec->title_len);
    chimera_part_t parts[CHIMERA_MAX_PARTS];
    size_t n_parts = self->chimera == NULL ? 0 :
        chimera_finder_run(self->chimera, data + rec->seq_from,
                           rec->seq_len, parts);
    if (n_parts < 2) {
      /* (an empty read is analyzed as well, and counted) */
      trim_part(self, batch, rec, 0, (long)rec->seq_len - 1, 1, 1, true,
                out, counts);
      continue;
    }
    size_t parts_len = 0;
    bool write = self->config->chimeras != READS_FILTER;
    for (size_t p = 0; p < n_parts; p++) {
      trim_part(self, batch, rec, parts[p].from, parts[p].to, p + 1,
                n_parts, write, out, counts);
      parts_len += (size_t)(parts[p].to - parts[p].from + 1);
    }
    counter_add_split(counts, n_parts, rec->seq_len, parts_len);
  }
}
