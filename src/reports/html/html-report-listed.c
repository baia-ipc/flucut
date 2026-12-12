/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include "html-page.h"
#include "html-report-listed.h"
#include "html-report-markup.h"
#include "numutils.h"

/* what the list says of the motif, in words */
static const char* listing_text(const cleavage_result_t *site) {
  switch (site->listed.listing) {
    case CLEAVAGE_LISTED_AS_HIGH:
      return "listed as high pathogenicity";
    case CLEAVAGE_LISTED_AS_LOW:
      return "listed as low pathogenicity";
    case CLEAVAGE_LISTED_AS_BOTH:
      return "listed as both low and high pathogenicity";
    default:
      /* OFFLU: more than one basic residue where the low pathogenicity
         site has one goes to a reference laboratory */
      return site->wide_basic_run > 1
          ? "not listed, with more than one basic residue at the cleavage: "
            "a reference laboratory interprets it, and a new motif is "
            "tested in vivo"
          : "not listed, with one basic residue at the cleavage, as the "
            "low pathogenicity sites";
  }
}

/* where the list has the motif: for each row the virus or clade (with
   LP or HP where the rows differ), then the tables */
static void listed_where(const cleavage_result_t *site, char *buf, size_t n) {
  enum { MAX_ROWS = 16 };
  const cleavage_listed_t *rows[MAX_ROWS];
  size_t k = cleavage_listed_entries(site->listed.aa, rows, MAX_ROWS);
  if (k > MAX_ROWS)
    k = MAX_ROWS;
  bool both = site->listed.listing == CLEAVAGE_LISTED_AS_BOTH;
  size_t len = 0;
  unsigned tables = 0;
  buf[0] = '\0';
  for (size_t i = 0; i < k && len < n; i++) {
    int w = snprintf(buf + len, n - len, "%s%s%s%s%s", i > 0 ? "; " : "",
                     rows[i]->source, both ? " (" : "",
                     both ? cleavage_listed_phenotype_name(rows[i]->phenotype)
                          : "", both ? ")" : "");
    if (w < 0 || (size_t)w >= n - len)
      break;
    len += (size_t)w;
    tables |= 1u << rows[i]->table;
  }
  const char *sep = " (table";
  for (unsigned t = 1; t < 8; t++) {
    if (!(tables & (1u << t)))
      continue;
    int w = snprintf(buf + len, n - len, "%s %u", sep, t);
    if (w < 0 || (size_t)w >= n - len)
      return;
    len += (size_t)w;
    sep = ",";
  }
  if (tables != 0 && len + 2 <= n)
    snprintf(buf + len, n - len, ")");
}

void listed_write_rows(html_writer_t *w, const cleavage_result_t *site) {
  assert(w != NULL);
  assert(site != NULL);
  if (!site->listing_applies)
    return;
  markup_open_row(w);
  markup_td(w, "motif over %d residues", CLEAVAGE_WIDE_AA);
  if (site->wide_reads == 0) {
    markup_td(w, "no read carries all of them");
  } else {
    markup_td(w, "%s (%s of %s)", site->wide_aa,
              percent_text(site->wide_motif_reads, site->wide_reads).s,
              html_num(site->wide_reads).s);
  }
  html_close(w);
  if (site->wide_reads == 0)
    return;
  markup_open_row(w);
  markup_td(w, "list of OFFLU");
  if (site->listed.listing == CLEAVAGE_NOT_LISTED) {
    markup_td(w, "%s", listing_text(site));
  } else {
    char where[1024];
    listed_where(site, where, sizeof(where));
    markup_td(w, "%s: %s in %s viruses: %s", site->listed.aa,
              listing_text(site), site->listed.subtype, where);
  }
  html_close(w);
}
