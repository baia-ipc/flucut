/* (c) 2026 Giorgio Gonnella */

/*
   The motif of the cleavage site over the wider window, and what the
   list of OFFLU says of it (cleavage-listed.h), as rows of the table
   "more on this site" of the report.
*/

#ifndef HTML_REPORT_LISTED_H
#define HTML_REPORT_LISTED_H

#include "cleavage-counts.h"
#include "html-writer.h"

/* The rows of <site> (nothing if the list does not apply: the HA is not
   an H5 or an H7) */
void listed_write_rows(html_writer_t *w, const cleavage_result_t *site);

#endif
