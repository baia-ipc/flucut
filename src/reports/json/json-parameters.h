/* (c) 2026 Giorgio Gonnella */

/*
   The parameters of the run in the JSON summary: the options, the
   choice of the scheme (-s auto) and the check of the platform, as
   members of the open object.
*/

#ifndef JSON_PARAMETERS_H
#define JSON_PARAMETERS_H

#include "json-writer.h"
#include "report.h"

/* Write the members of the parameters of the run <r> to the open object */
void json_parameters_write(json_writer_t *w, const report_t *r);

#endif
