/* (c) 2026 Giorgio Gonnella */

#include <stdio.h>
#include "amplicon.h"
#include "auto-settings.h"
#include "live.h"
#include "options-help.h"
#include "options.h"
#include "argparse-def.h"
#include "reference.h"
#include "worker.h"
#include "scheme.h"

#define PURPOSE "Remove the primers of the multisegment RT-PCR of " \
  "influenza A and B\n" \
  "from the reads, before the assembly (e.g. with IRMA)\n" \
  "\n" \
  "Usage:\n" \
  "   %s [options] <input>...\n" \
  "\n" \
  "Arguments:\n" \
  "   <input>  FASTQ (optionally gzipped) or unaligned BAM file, or a\n" \
  "            directory of such files (e.g. a barcode directory of a\n" \
  "            MinKNOW run); a directory with barcode* subdirectories\n" \
  "            (e.g. fastq_pass) gives one output for each of them; the\n" \
  "            trimmed reads of each are written to\n" \
  "            <outdir>/<name>.fastq.gz, where <name> is the name of the\n" \
  "            file without its suffix, or that of the directory\n" \
  "\n" \
  "Options:\n" \
  "   -o, --outdir <dir>     output directory (default: " \
  OPTIONS_DEFAULT_OUTDIR ")\n" \
  "   -s, --scheme <name>    primer scheme (see below), or auto: the\n" \
  "                          scheme of influenza A chosen by the primer\n" \
  "                          tails found in the first reads, with the\n" \
  "                          primers of influenza B if --virus has it\n" \
  "                          (default: auto)\n" \
  "   --virus <a|b|both>     the types of influenza expected in the run\n" \
  "                          (default: both): it chooses the primers\n" \
  "                          searched and the references used; the type\n" \
  "                          of each sample is read from the references\n" \
  "                          its reads are located in\n" \
  "   -r, --references <f>   FASTA of segment references: each read end is\n" \
  "                          classified as terminal or internally primed,\n" \
  "                          the conserved termini are then kept at the\n" \
  "                          terminal ends (complete segment ends) and the\n" \
  "                          whole primer removed elsewhere. Default: the\n" \
  "                          set of the configuration file, else a\n" \
  "                          built-in flu A set, downloaded on first use.\n" \
  "                          -r off: no references (every primer removed)\n" \
  "   -e, --max-errors <x>   errors allowed in a primer: a number of\n" \
  "                          bases; a percentage of its length (20%%, or\n" \
  "                          as a fraction below 1: 0.2); or auto: 20%%,\n" \
  "                          or 30%% if the primers of the first reads\n" \
  "                          have at least 4%% errors per base;\n" \
  "                          with -p illumina, auto is 15%%\n" \
  "                          (default: auto)\n" \
  "   -p, --platform <p>     nanopore: whole amplicons, with flanks and\n" \
  "                          adapters before the primers; illumina:\n" \
  "                          fragments of the amplicons (e.g.\n" \
  "                          tagmentation), the primer only at the read\n" \
  "                          start: window " XSTR(OPTIONS_ILLUMINA_WINDOW) \
  ", adapters none; auto: read\n" \
  "                          from the lengths of the first reads,\n" \
  "                          nanopore unless they are clearly Illumina\n" \
  "                          reads (default: auto). A platform given is\n" \
  "                          checked against the first reads: flucut\n" \
  "                          stops if they are clearly of the other one\n" \
  "   --no-platform-check    run with the platform of -p even if the\n" \
  "                          first reads are clearly of the other one\n" \
  "   -w, --window <n>       a primer must lie within <n> bases of its\n" \
  "                          end of the read (default: " \
  XSTR(AMPLICON_DEFAULT_WINDOW) "; illumina: " \
  XSTR(OPTIONS_ILLUMINA_WINDOW) ")\n" \
  "   -m, --min-length <n>   shorter reads after trimming are not\n" \
  "                          written (default: " \
  XSTR(OPTIONS_DEFAULT_MIN_LENGTH) "; illumina: " \
  XSTR(OPTIONS_ILLUMINA_MIN_LENGTH) ")\n" \
  "   -j, --threads <n>      threads (default: " \
  XSTR(OPTIONS_DEFAULT_THREADS) "; the output does not\n" \
  "                          depend on it)\n" \
  "   --compress-level <n>   gzip compression level of the outputs, " \
  XSTR(WORKER_MIN_COMPRESS_LEVEL) " to\n" \
  "                          " XSTR(WORKER_MAX_COMPRESS_LEVEL) \
  " (default: " XSTR(WORKER_DEFAULT_COMPRESS_LEVEL) "; higher: smaller, " \
  "slower)\n" \
  "   --no-tags              do not append the tags to the read titles\n" \
  "   --markers <on|off>     read the amino-acid markers in the reads\n" \
  "                          placed on a segment (default: on)\n" \
  "   --chimeras <how>       a read which contains several amplicons,\n" \
  "                          joined end to end: keep (written whole), cut\n" \
  "                          (each amplicon a record; default) or filter\n" \
  "                          (not written)\n" \
  "   --by-category          write the reads of each input to seven files,\n" \
  "                          by category (the tag ct), instead of one:\n" \
  "                          <name>.terminal_5p.fastq.gz (5' terminal\n" \
  "                          reads),\n" \
  "                          <name>.internal_5p.fastq.gz (internally\n" \
  "                          primed at the 5' end),\n" \
  "                          <name>.internal_3p.fastq.gz\n" \
  "                          (at the 3' end only), <name>.deletion.fastq.gz\n" \
  "                          (internal deletions), <name>.fragment.fastq.gz\n" \
  "                          (placed on a segment, no 5' primer),\n" \
  "                          <name>.unplaced_amplicon.fastq.gz (complete\n" \
  "                          amplicons on no segment) and\n" \
  "                          <name>.unplaced_fragment.fastq.gz (the other\n" \
  "                          reads on no segment); needs the references\n" \
  "   --deletions <how>      a read with an internal deletion: keep\n" \
  "                          (written whole), cut (its two flanks, cut at\n" \
  "                          the junction and at the short deletions next\n" \
  "                          to it: <read>_j1, <read>_j2, ...; default)\n" \
  "                          or filter (not written); cut and filter need\n" \
  "                          the references (with -r off, the reads are\n" \
  "                          written whole)\n" \
  "   --internal-primers <how>  the primer bases of an end which is not\n" \
  "                          confidently a segment terminus (internal\n" \
  "                          priming, not located, or the primer of the\n" \
  "                          other end of the scheme at the end of the\n" \
  "                          read which has none of its own): remove (the\n" \
  "                          whole primer, tail included; default) or\n" \
  "                          keep (the conserved terminus of the primer\n" \
  "                          stays in the read); keep needs the\n" \
  "                          references\n" \
  "   --tails <how>          what lies outside the conserved terminus of\n" \
  "                          a primer which is kept (its tail, adapters,\n" \
  "                          barcodes): remove (default) or keep; keep\n" \
  "                          needs the references\n" \
  "   --unplaced <how>       the reads which the references place on no\n" \
  "                          segment: keep (default), filter (none\n" \
  "                          written), filter-amplicon (the complete\n" \
  "                          amplicons of the length of a segment not\n" \
  "                          written) or filter-fragment (the other\n" \
  "                          reads not written); the filters need the\n" \
  "                          references\n" \
  "   --adapters <kits>      the Nanopore adapters searched at the read\n" \
  "                          ends without a primer: a comma-separated\n" \
  "                          list of " ADAPTERS_KITS ", or none\n" \
  "                          (default: " ADAPTERS_DEFAULT ")\n" \
  "   --resume               continue an interrupted run in the same\n" \
  "                          output directory: the samples already\n" \
  "                          trimmed (in the live mode: the files\n" \
  "                          already processed) are skipped\n" \
  "\n" \
  "Live mode (a MinKNOW run in progress):\n" \
  "   --live                 process the files of the input directories as\n" \
  "                          they are written, appending to the outputs and\n" \
  "                          updating the tables and reports after each\n" \
  "                          file; stop at the end of the run (a file\n" \
  "                          " LIVE_END_FILES " in an input\n" \
  "                          directory or its parent), after --timeout, or\n" \
  "                          with Ctrl-C\n" \
  "   --timeout <t>          also stop after <t> without new files (e.g.\n" \
  "                          30s, 60m, 2h; a number: minutes; default:\n" \
  "                          none)\n" \
  "   --min-age <t>          process a file only <t> after its last\n" \
  "                          change (e.g. 30s, 2m; a number: seconds;\n" \
  "                          default: " XSTR(OPTIONS_DEFAULT_MIN_AGE) "s)\n" \
  "   --scan-interval <s>    seconds between the scans of the input\n" \
  "                          directories (default: " \
  XSTR(OPTIONS_DEFAULT_SCAN_INTERVAL) ")\n" \
  "\n" \
  "Classification against the references (with --references):\n" \
  "   --probe-len <n>        bases after the primer located in the\n" \
  "                          references (default: " \
  XSTR(REFERENCE_DEFAULT_PROBE_LEN) ", minimum: " \
  XSTR(REFERENCE_MIN_PROBE_LEN) ")\n" \
  "   --probe-errors <x>     errors allowed in a probe, as a percentage\n" \
  "                          of its length (20%%) or a fraction (0.2)\n" \
  "                          (default: 20%%)\n" \
  "   --terminal-window <n>  a probe within <n> bases of the terminus of\n" \
  "                          its reference is terminal (default: " \
  XSTR(REFERENCE_DEFAULT_TERMINAL_WINDOW) ")\n" \
  "   --exhaustive-search    align each probe to the whole of every\n" \
  "                          reference, without the k-mer index (slower;\n" \
  "                          for checking the index)\n" \
  "   --segment <s>          classify the read ends against the references\n" \
  "                          of one segment only, given by its number\n" \
  "                          (1-8) or gene (e.g. HA), for runs of that\n" \
  "                          segment alone: faster, and no chance matches\n" \
  "                          in the other segments; the reads of other\n" \
  "                          segments are then not located (every primer\n" \
  "                          base removed); the report shows that segment\n" \
  "                          (default: all segments)\n" \
  "   --report-segment <s>   show in the HTML report only the references\n" \
  "                          of one segment, given by its number (1-8) or\n" \
  "                          gene (e.g. HA): its putative internal priming sites,\n" \
  "                          complete amplicons and coverage; the\n" \
  "                          trimming and the other outputs do not change\n" \
  "                          (default: all segments)\n" \
  "\n" \
  COMMON_OPTS_HELP

/* the help, with the list of the built-in schemes */
void options_print_purpose(FILE *stream, const char *progname) {
  fprintf(stream, PURPOSE, progname);
  fputs("\nPrimer schemes:", stream);
  for (const char *const *n = scheme_builtin_names(); *n != NULL; n++)
    fprintf(stream, " %s", *n);
  fputs(", or several joined by + (e.g. opti+ibv-ga2)\n", stream);
}
