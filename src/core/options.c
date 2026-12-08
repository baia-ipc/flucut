/* (c) 2026 Giorgio Gonnella */

#include <math.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include "options-help.h"
#include "options.h"
#include "numutils.h"
#include "argparse-def.h"
#include "amplicon.h"
#include "auto-settings.h"
#include "platform-check.h"
#include "live.h"
#include "strutils.h"
#include "worker.h"
#include "reference.h"
#include "scheme.h"
#include "virus.h"
#include "segments.h"

/* the long options without a short form */
enum {
  OPT_PROBE_LEN = 256,
  OPT_PROBE_ERRORS,
  OPT_TERMINAL_WINDOW,
  OPT_NO_TAGS,
  OPT_CHIMERAS,
  OPT_BY_CATEGORY,
  OPT_DELETIONS,
  OPT_INTERNAL_PRIMERS,
  OPT_TAILS,
  OPT_UNPLACED,
  OPT_EXHAUSTIVE,
  OPT_ADAPTERS,
  OPT_LIVE,
  OPT_TIMEOUT,
  OPT_MIN_AGE,
  OPT_SCAN_INTERVAL,
  OPT_RESUME,
  OPT_COMPRESS_LEVEL,
  OPT_PLATFORM,
  OPT_NO_PLATFORM_CHECK,
  OPT_REPORT_SEGMENT,
  OPT_SEGMENT,
  OPT_VIRUS,
  OPT_MARKERS,
};

/* the help, with the list of the built-in schemes (options-help.h) */
#undef PRINT_PURPOSE
#define PRINT_PURPOSE(STREAM) options_print_purpose(STREAM, argv[0])

/* whether <s> is written as a percentage (it ends with '%') */
static bool is_percent(const char *s) {
  size_t len = strlen(s);
  return len > 0 && s[len - 1] == '%';
}

/* log the values of the options (verbose) */
static void log_options(Logger *parse_logger, const options_t *self,
    virus_type_t numbering) {
  PARSE_LOG("Inputs: %zu\n", self->n_inputs);
  PARSE_LOG("Output directory: %s\n", self->outdir);
  PARSE_LOG("Virus: %s\n", virus_set_name(self->virus));
  PARSE_LOG("Scheme: %s\n", self->scheme);
  PARSE_LOG("Trimming: %s\n",
            self->policy == TRIM_PRIMER ? "all primer bases" :
            "primer bases, the conserved termini kept at terminal ends");
  PARSE_LOG("Internal primers: %s\n",
            self->keep_internal_primers ? "kept" : "removed");
  PARSE_LOG("Tails: %s\n", self->keep_tails ? "kept" : "removed");
  PARSE_LOG("References: %s\n",
            self->references == NULL ? "none" : self->references);
  if (self->max_errors == OPTIONS_MAX_ERRORS_AUTO)
    PARSE_LOG("Errors in a primer: auto\n");
  else if (self->max_errors < 1)
    PARSE_LOG("Errors in a primer: %g%% of its length\n",
              100 * self->max_errors);
  else
    PARSE_LOG("Errors in a primer: %g\n", self->max_errors);
  PARSE_LOG("Platform: %s%s\n", self->platform_auto ? "auto" :
            self->illumina ? "illumina" : "nanopore",
            self->platform_auto || self->platform_check ? "" :
            " (not checked against the reads)");
  PARSE_LOG("Window: %ld\n", self->window);
  PARSE_LOG("Minimum length: %zu\n", self->min_length);
  PARSE_LOG("Outputs: %s\n", self->by_category ?
            "a file for each category of reads" : "a file for each input");
  PARSE_LOG("Reads with several amplicons: %s\n",
            reads_action_name(self->chimeras));
  PARSE_LOG("Reads with an internal deletion: %s\n",
            reads_action_name(self->deletions));
  PARSE_LOG("Reads on no segment: %s\n",
            unplaced_action_name(self->unplaced));
  PARSE_LOG("Adapters: %s\n", self->adapters);
  if (self->live) {
    PARSE_LOG("Live mode: timeout %ld s (0: none), minimum age %ld s, "
              "scan interval %g s%s\n", self->live_timeout,
              self->live_min_age, self->live_scan_interval,
              self->resume ? ", resume" : "");
  }
  if (self->segment != 0)
    PARSE_LOG("Classification: against segment %d (%s) only\n",
              segments_number(self->segment, numbering),
              segments_gene(self->segment));
  if (self->report_segment != 0)
    PARSE_LOG("Report: segment %d (%s) only\n",
              segments_number(self->report_segment, numbering),
              segments_gene(self->report_segment));
  PARSE_LOG("Threads: %zu\n", self->threads);
  PARSE_LOG("Compression level: %d\n", self->compress_level);
}

void options_parse(options_t *self, int argc, char *argv[],
    Logger **logger) {
  PARSE_START;
  self->outdir = OPTIONS_DEFAULT_OUTDIR;
  self->virus = VIRUS_SET_BOTH;
  /* NULL: the scheme of the types expected, chosen below */
  self->scheme = NULL;
  self->max_errors = OPTIONS_DEFAULT_MAX_ERRORS;
  self->window = AMPLICON_DEFAULT_WINDOW;
  self->references = NULL;
  self->references_off = false;
  self->probe_len = REFERENCE_DEFAULT_PROBE_LEN;
  self->probe_error_rate = REFERENCE_DEFAULT_MAX_ERROR_RATE;
  self->terminal_window = REFERENCE_DEFAULT_TERMINAL_WINDOW;
  self->exhaustive_search = false;
  self->report_segment = 0;
  self->segment = 0;
  /* the segments are given by a number in the numbering of a type, so
     they are read after the options, when --virus is known */
  const char *segment_arg = NULL, *report_segment_arg = NULL;
  self->min_length = OPTIONS_DEFAULT_MIN_LENGTH;
  self->tags = true;
  self->markers = true;
  self->chimeras = READS_CUT;
  self->unplaced = UNPLACED_KEEP;
  bool deletions_given = false;
  self->adapters = ADAPTERS_DEFAULT;
  self->illumina = false;
  self->platform_auto = true;
  self->platform_check = true;
  self->window_given = false;
  self->adapters_given = false;
  self->min_length_given = false;
  self->live = false;
  self->live_timeout = 0;
  self->live_min_age = OPTIONS_DEFAULT_MIN_AGE;
  self->live_scan_interval = OPTIONS_DEFAULT_SCAN_INTERVAL;
  self->resume = false;
  self->by_category = false;
  self->deletions = READS_CUT;
  self->keep_internal_primers = false;
  self->keep_tails = false;
  bool timeout_given = false, min_age_given = false,
       scan_interval_given = false;
  self->threads = OPTIONS_DEFAULT_THREADS;
  self->compress_level = WORKER_DEFAULT_COMPRESS_LEVEL;
  static struct option longopts[] = {
    {"outdir", required_argument, NULL, 'o'},
    {"scheme", required_argument, NULL, 's'},
    {"platform", required_argument, NULL, 'p'},
    {"no-platform-check", no_argument, NULL, OPT_NO_PLATFORM_CHECK},
    {"references", required_argument, NULL, 'r'},
    {"max-errors", required_argument, NULL, 'e'},
    {"window", required_argument, NULL, 'w'},
    {"min-length", required_argument, NULL, 'm'},
    {"threads", required_argument, NULL, 'j'},
    {"compress-level", required_argument, NULL, OPT_COMPRESS_LEVEL},
    {"no-tags", no_argument, NULL, OPT_NO_TAGS},
    {"markers", required_argument, NULL, OPT_MARKERS},
    {"chimeras", required_argument, NULL, OPT_CHIMERAS},
    {"by-category", no_argument, NULL, OPT_BY_CATEGORY},
    {"deletions", required_argument, NULL, OPT_DELETIONS},
    {"internal-primers", required_argument, NULL, OPT_INTERNAL_PRIMERS},
    {"tails", required_argument, NULL, OPT_TAILS},
    {"unplaced", required_argument, NULL, OPT_UNPLACED},
    {"adapters", required_argument, NULL, OPT_ADAPTERS},
    {"live", no_argument, NULL, OPT_LIVE},
    {"timeout", required_argument, NULL, OPT_TIMEOUT},
    {"min-age", required_argument, NULL, OPT_MIN_AGE},
    {"scan-interval", required_argument, NULL, OPT_SCAN_INTERVAL},
    {"resume", no_argument, NULL, OPT_RESUME},
    {"probe-len", required_argument, NULL, OPT_PROBE_LEN},
    {"probe-errors", required_argument, NULL, OPT_PROBE_ERRORS},
    {"terminal-window", required_argument, NULL, OPT_TERMINAL_WINDOW},
    {"exhaustive-search", no_argument, NULL, OPT_EXHAUSTIVE},
    {"report-segment", required_argument, NULL, OPT_REPORT_SEGMENT},
    {"segment", required_argument, NULL, OPT_SEGMENT},
    {"virus", required_argument, NULL, OPT_VIRUS},
    COMMON_LONGOPTS
    LONGOPTS_END
  };
  int c;
  double x;
  opterr = 0;
  while ((c = getopt_long(argc, argv, COMMON_OPTS_STR "o:s:r:e:w:m:j:p:",
                          longopts, NULL)) != -1) {
    switch (c) {
      case 'o':
        if (optarg[0] == '\0')
          OPT_ERR(c, "the output directory is empty");
        self->outdir = optarg;
        break;
      case 's':
        if (strcasecmp(optarg, OPTIONS_SCHEME_AUTO) == 0)
          self->scheme = OPTIONS_SCHEME_AUTO;
        else if (scheme_is_builtin(optarg))
          self->scheme = optarg;
        else
          OPT_ERR(c, "unknown scheme '%s' (see the list below)", optarg);
        break;
      case 'r':
        if (strcmp(optarg, "off") == 0) {
          self->references = NULL;
          self->references_off = true;
        } else {
          self->references = optarg;
          self->references_off = false;
        }
        break;
      case 'e':
        if (strcmp(optarg, "auto") == 0) {
          self->max_errors = OPTIONS_MAX_ERRORS_AUTO;
          break;
        }
        if (is_percent(optarg)) {
          if (!parse_percent(optarg, &x))
            OPT_ERR(c, "a percentage from 0%% to below 100%% expected "
                    "('%s' found)", optarg);
        } else if (!parse_double(optarg, &x) || x < 0 ||
                   (x >= 1 && x != floor(x)))
          OPT_ERR(c, "a percentage (20%%), a fraction below 1, a whole "
                  "number of bases or auto expected ('%s' found)", optarg);
        self->max_errors = x;
        break;
      case 'w':
        PARSE_INTEGER_OPT_MIN(c, &self->window, 0);
        self->window_given = true;
        break;
      case 'p':
        self->platform_auto = strcmp(optarg, "auto") == 0;
        if (strcmp(optarg, "nanopore") == 0 || self->platform_auto)
          self->illumina = false;
        else if (strcmp(optarg, "illumina") == 0)
          self->illumina = true;
        else
          OPT_ERR(c, "nanopore, illumina or auto expected ('%s' found)",
                  optarg);
        break;
      case OPT_NO_PLATFORM_CHECK:
        self->platform_check = false;
        break;
      case 'm':
        PARSE_INTEGER_OPT_MIN(c, &self->min_length, 1);
        self->min_length_given = true;
        break;
      case 'j':
        PARSE_INTEGER_OPT_MIN_MAX(c, &self->threads, 1,
                                  OPTIONS_MAX_THREADS);
        break;
      case OPT_COMPRESS_LEVEL:
        {
          long v;
          if (!argparse_long(optarg, &v) || v < WORKER_MIN_COMPRESS_LEVEL ||
              v > WORKER_MAX_COMPRESS_LEVEL)
            PARSE_ERR("Option '--compress-level': an integer >= "
                      XSTR(WORKER_MIN_COMPRESS_LEVEL) " and <= "
                      XSTR(WORKER_MAX_COMPRESS_LEVEL) " expected ('%s' "
                      "found)", optarg);
          self->compress_level = (int)v;
        }
        break;
      case OPT_NO_TAGS:
        self->tags = false;
        break;
      case OPT_MARKERS:
        if (strcmp(optarg, "on") != 0 && strcmp(optarg, "off") != 0)
          PARSE_ERR("Option '--markers': on or off expected ('%s' found)",
                    optarg);
        self->markers = strcmp(optarg, "on") == 0;
        break;
      case OPT_INTERNAL_PRIMERS:
        if (strcmp(optarg, "remove") != 0 && strcmp(optarg, "keep") != 0)
          PARSE_ERR("Option '--internal-primers': remove or keep expected "
                    "('%s' found)", optarg);
        self->keep_internal_primers = strcmp(optarg, "keep") == 0;
        break;
      case OPT_TAILS:
        if (strcmp(optarg, "remove") != 0 && strcmp(optarg, "keep") != 0)
          PARSE_ERR("Option '--tails': remove or keep expected "
                    "('%s' found)", optarg);
        self->keep_tails = strcmp(optarg, "keep") == 0;
        break;
      case OPT_CHIMERAS:
        if (!reads_action_parse(optarg, true, &self->chimeras))
          PARSE_ERR("Option '--chimeras': keep, cut or filter expected "
                    "('%s' found)", optarg);
        break;
      case OPT_LIVE:
        self->live = true;
        break;
      case OPT_TIMEOUT:
        if (!parse_duration(optarg, 60, &self->live_timeout) ||
            self->live_timeout == 0)
          PARSE_ERR("Option '--timeout': a positive duration expected, "
                    "e.g. 30s, 60m, 2h ('%s' found)", optarg);
        timeout_given = true;
        break;
      case OPT_MIN_AGE:
        if (!parse_duration(optarg, 1, &self->live_min_age))
          PARSE_ERR("Option '--min-age': a duration expected, e.g. 30s, "
                    "2m ('%s' found)", optarg);
        min_age_given = true;
        break;
      case OPT_SCAN_INTERVAL:
        if (!parse_double(optarg, &x) || x <= 0 ||
            x > OPTIONS_MAX_SCAN_INTERVAL)
          PARSE_ERR("Option '--scan-interval': a number of seconds > 0 and "
                    "<= " XSTR(OPTIONS_MAX_SCAN_INTERVAL) " expected ('%s' "
                    "found)", optarg);
        self->live_scan_interval = x;
        scan_interval_given = true;
        break;
      case OPT_RESUME:
        self->resume = true;
        break;
      case OPT_BY_CATEGORY:
        self->by_category = true;
        break;
      case OPT_DELETIONS:
        if (!reads_action_parse(optarg, true, &self->deletions))
          PARSE_ERR("Option '--deletions': keep, cut or filter expected "
                    "('%s' found)", optarg);
        deletions_given = true;
        break;
      case OPT_UNPLACED:
        if (!unplaced_action_parse(optarg, &self->unplaced))
          PARSE_ERR("Option '--unplaced': keep, filter, filter-amplicon or "
                    "filter-fragment expected ('%s' found)", optarg);
        break;
      case OPT_ADAPTERS:
        if (!adapters_valid(optarg))
          PARSE_ERR("Option '--adapters': a comma-separated list of "
                    ADAPTERS_KITS ", or none, expected ('%s' found)",
                    optarg);
        self->adapters = optarg;
        self->adapters_given = true;
        break;
      case OPT_EXHAUSTIVE:
        self->exhaustive_search = true;
        break;
      case OPT_SEGMENT:
        segment_arg = optarg;
        break;
      case OPT_REPORT_SEGMENT:
        report_segment_arg = optarg;
        break;
      case OPT_VIRUS:
        if (!virus_set_parse(optarg, &self->virus))
          PARSE_ERR("Option '--virus': a, b or both expected ('%s' "
                    "found)", optarg);
        break;
      case OPT_PROBE_LEN:
        {
          long v;
          if (!argparse_long(optarg, &v) || v < REFERENCE_MIN_PROBE_LEN)
            PARSE_ERR("Option '--probe-len': an integer >= %d expected "
                      "('%s' found)", REFERENCE_MIN_PROBE_LEN, optarg);
          self->probe_len = (size_t)v;
        }
        break;
      case OPT_PROBE_ERRORS:
        if (is_percent(optarg) ? !parse_percent(optarg, &x) :
            (!parse_double(optarg, &x) || x < 0 || x >= 1))
          PARSE_ERR("Option '--probe-errors': a percentage below 100%% or "
                    "a fraction >= 0 and < 1 expected ('%s' found)", optarg);
        self->probe_error_rate = x;
        break;
      case OPT_TERMINAL_WINDOW:
        {
          long v;
          if (!argparse_long(optarg, &v) || v < 0)
            PARSE_ERR("Option '--terminal-window': an integer >= 0 "
                      "expected ('%s' found)", optarg);
          self->terminal_window = v;
        }
        break;
      COMMON_OPTS_PARSE_CASES;
    }
  }
  CHECK_MIN_NARGS(1);
  /* the primers of the types expected, unless a scheme was given */
  /* the scheme of influenza A chosen from the reads, unless a scheme
     was given (with --virus b, the scheme of influenza B: see
     scheme_choice_init) */
  if (self->scheme == NULL)
    self->scheme = OPTIONS_SCHEME_AUTO;
  /* a segment given by its number is in the numbering of the type
     expected (influenza B numbers PB1 1 and PB2 2, see segments.h); a
     gene name is the same in both types */
  virus_type_t numbering = virus_set_main(self->virus);
  if (segment_arg != NULL) {
    self->segment = segments_parse(segment_arg, numbering);
    if (self->segment == 0)
      PARSE_ERR("Option '--segment': a segment number (1-%d) or gene "
                "(e.g. HA) expected ('%s' found)", SEGMENTS_N,
                segment_arg);
  }
  if (report_segment_arg != NULL) {
    self->report_segment = segments_parse(report_segment_arg, numbering);
    if (self->report_segment == 0)
      PARSE_ERR("Option '--report-segment': a segment number (1-%d) "
                "or gene (e.g. HA) expected ('%s' found)", SEGMENTS_N,
                report_segment_arg);
  }
  /* the trimming mode follows from the references: with them, the
     conserved termini are kept at the ends known to be terminal
     (see amplicon.h); without them, every primer-derived base is
     removed (no end can be classified, so none can be spared) */
  self->policy = self->references_off ? TRIM_PRIMER : TRIM_TERMINUS;
  if (self->report_segment != 0 && self->references_off)
    PARSE_ERR("Option '--report-segment': the references are required "
              "(not -r off)");
  if (self->segment != 0 && self->references_off)
    PARSE_ERR("Option '--segment': the references are required (not -r "
              "off)");
  if (self->by_category && self->references_off)
    PARSE_ERR("Option '--by-category': the references are required (not "
              "-r off)");
  /* the categories need the references: without them the reads with an
     internal deletion are written whole, unless something else was
     asked */
  if (self->references_off && self->deletions != READS_KEEP) {
    if (deletions_given)
      PARSE_ERR("Option '--deletions': %s needs the references (not -r "
                "off)", reads_action_name(self->deletions));
    self->deletions = READS_KEEP;
  }
  /* without references no end is classified and every primer is removed
     whole: there is nothing to keep */
  if (self->references_off &&
      (self->keep_internal_primers || self->keep_tails))
    PARSE_ERR("Option '--%s': keep needs the references (not -r off)",
              self->keep_internal_primers ? "internal-primers" : "tails");
  if (self->references_off && self->unplaced != UNPLACED_KEEP)
    PARSE_ERR("Option '--unplaced': %s needs the references (not -r off)",
              unplaced_action_name(self->unplaced));
  for (size_t k = 0; k < READ_N_CATEGORIES; k++)
    self->filtered[k] = false;
  self->filtered[READ_CATEGORY_DELETION] = self->deletions == READS_FILTER;
  unplaced_action_apply(self->unplaced, self->filtered);
  /* the report of a run classified against one segment shows that
     segment (the others have no located reads) */
  if (self->segment != 0 && self->report_segment != 0 &&
      self->report_segment != self->segment)
    PARSE_ERR("Option '--report-segment': with --segment, the same "
              "segment is expected (or leave it out)");
  if (self->segment != 0)
    self->report_segment = self->segment;
  if (self->platform_auto && !self->platform_check)
    PARSE_ERR("Option '--no-platform-check': a platform is required (-p "
              "nanopore or -p illumina)");
  /* the settings of the platform, unless given (with -p auto, those of
     nanopore until the reads are read) */
  options_set_platform(self, self->illumina);
  /* the options of the live mode require it */
  if (timeout_given && !self->live)
    PARSE_ERR("Option '--timeout': the live mode (--live) is required");
  if (min_age_given && !self->live)
    PARSE_ERR("Option '--min-age': the live mode (--live) is required");
  if (scan_interval_given && !self->live)
    PARSE_ERR("Option '--scan-interval': the live mode (--live) is "
              "required");
  if (self->live)
    for (int i = optind; i < argc; i++) {
      struct stat st;
      if (stat(argv[i], &st) != 0 || !S_ISDIR(st.st_mode))
        PARSE_ERR("Option '--live': the inputs must be directories ('%s' "
                  "found)", argv[i]);
    }
  self->inputs = argv + optind;
  self->n_inputs = (size_t)(argc - optind);
  self->show_banner = !quiet && logfile == stderr &&
                      isatty(fileno(stderr));
  /* (a log file is written line by line, so that a run can be followed) */
  if (logfile != stderr)
    setvbuf(logfile, NULL, _IOLBF, 0);
  INIT_LOGGER(*logger);
  log_options(parse_logger, self, numbering);
}

void options_set_platform(options_t *self, bool illumina) {
  self->illumina = illumina;
  if (!self->window_given)
    self->window = illumina ? OPTIONS_ILLUMINA_WINDOW :
                   AMPLICON_DEFAULT_WINDOW;
  if (!self->min_length_given)
    self->min_length = illumina ? OPTIONS_ILLUMINA_MIN_LENGTH :
                       OPTIONS_DEFAULT_MIN_LENGTH;
  if (!self->adapters_given)
    self->adapters = illumina ? "none" : ADAPTERS_DEFAULT;
}
