/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include <string.h>
#include "cleavage-counts.h"
#include "cleavage-site.h"
#include "qc-flags.h"
#include "report.h"
#include "sample-messages.h"

/* the segments of the haemagglutinin and of the neuraminidase (see
   segments.h) */
#define SEGMENT_HA 4
#define SEGMENT_NA 6

/* the subtype of the HA (the H of "H5N1") or of the NA (its N) named by
   a reference, or the lineage of influenza B: <buf> is "" where there is
   none */
static void gene_subtype(const char *subtype, int segment, char *buf,
    size_t size) {
  buf[0] = '\0';
  if (subtype == NULL)
    return;
  const char *n = strchr(subtype, 'N');
  if (subtype[0] != 'H' || n == NULL)
    snprintf(buf, size, "%s", subtype);
  else if (segment == SEGMENT_NA)
    snprintf(buf, size, "%s", n);
  else
    snprintf(buf, size, "%.*s", (int)(n - subtype), subtype);
}

/* the references chosen for <segment>, as "name (subtype)" and how many
   more are kept as close, into <buf> */
static void chosen_text(const reference_index_t *index, const bool *chosen,
    int segment, char *buf, size_t size) {
  const fasta_t *fa = reference_index_fasta(index);
  snprintf(buf, size, "not chosen");
  for (size_t i = 0; i < fa->n_records; i++) {
    if (!chosen[i] || reference_index_segment(index, i) != segment)
      continue;
    char subtype[16];
    gene_subtype(reference_index_subtype_name(index,
                     reference_index_subtype(index, i)),
                 segment, subtype, sizeof(subtype));
    snprintf(buf, size, "%s%s%s%s", fa->records[i].name,
             subtype[0] != '\0' ? " (" : "", subtype,
             subtype[0] != '\0' ? ")" : "");
    return;
  }
}

void sample_log_references(const char *name, const reference_index_t *index,
    const bool *chosen, Logger *logger) {
  if (index == NULL || chosen == NULL)
    return;
  char ha[96], na[96];
  chosen_text(index, chosen, SEGMENT_HA, ha, sizeof(ha));
  chosen_text(index, chosen, SEGMENT_NA, na, sizeof(na));
  lprintf(logger, LOG_INFO, "%s: reference of the HA: %s; of the NA: %s\n",
          name, ha, na);
}

void sample_log_findings(const char *name, const counter_t *c,
    const fasta_t *refs, const options_t *opts, Logger *logger) {
  if (refs == NULL)
    return;
  qc_summary_t qc;
  qc_summary(refs, c, opts->segment, &qc);
  report_t r = {.options = opts, .references = refs};
  cleavage_result_t site;
  report_cleavage(&r, c, &site);
  lprintf(logger, LOG_INFO, "%s: influenza %s, %s; %zu of %zu segments "
          "found, %zu complete\n", name, virus_type_name(qc.virus),
          qc.subtype[0] != '\0' ? qc.subtype : "subtype not named",
          qc.n_found, qc.n_expected, qc.n_complete);
  if (site.found) {
    /* the residues before HA2, which decide how the site reads */
    size_t len = strlen(site.aa);
    const char *core = site.aa + (len > CLEAVAGE_CORE_AA ?
                                  len - CLEAVAGE_CORE_AA : 0);
    if (site.verdict == CLEAVAGE_TOO_FEW_READS)
      lprintf(logger, LOG_INFO, "%s: HA cleavage site: only %zu reads "
              "cover it\n", name, site.reads);
    else
      lprintf(logger, LOG_INFO, "%s: HA cleavage site %s (%s, %s, %zu "
              "reads)\n", name, core, cleavage_reading_name(site.reading),
              cleavage_verdict_name(site.verdict), site.reads);
  }
  qc_flags_t flags;
  qc_flags(counter_reads(c), &qc, true, &site, counter_markers(c),
           counter_subtype_reads(c), &flags);
  for (size_t i = 0; i < flags.n; i++)
    if (strcmp(flags.flags[i].key, "markers") == 0)
      lprintf(logger, LOG_INFO, "%s: markers to look at: %s\n", name,
              flags.flags[i].text);
}
