/* (c) 2026 Giorgio Gonnella */

#include <assert.h>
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
  if (site->listed.listing == CLEAVAGE_NOT_LISTED)
    markup_td(w, "%s", listing_text(site));
  else
    markup_td(w, "%s: %s (%s, table %zu)", site->listed.aa,
              listing_text(site), site->listed.first_source,
              site->listed.first_table);
  html_close(w);
}
