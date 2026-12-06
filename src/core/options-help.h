/* (c) 2026 Giorgio Gonnella */

/* The help text of the program (--help and the usage errors) */

#ifndef OPTIONS_HELP_H
#define OPTIONS_HELP_H

#include <stdio.h>

/* Print to <stream> the usage of the program <progname>, the options and
   the list of the built-in primer schemes */
void options_print_purpose(FILE *stream, const char *progname);

#endif
