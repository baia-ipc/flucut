# An outcome of each sample against a property of it (the exposed level
# against a reference level), with depth as a covariate and the
# clustering of samples in runs taken into account.
#
# A property of the flow cell (such as the chemistry) changes only between
# runs, so the contrast rests on the runs, not on the samples. The models,
# from the simplest (<term>: the term of the exposure, named by the
# dataset):
#
#   samples_independent       logistic regression, exposure only
#   depth_adjusted            logistic regression, exposure + depth
#   depth_adjusted_cluster    the same, standard errors robust to
#                             clustering by run (sandwich::vcovCL, HC1)
#   run_random_effect         exposure + depth + a random intercept per run
#                             (lme4::glmer, adaptive Gauss-Hermite)
#   run_random_effect_<term>_recorded   the same without the samples whose
#                             property is not recorded
#   run_random_effect_reads   the same with the reads of the sample as depth
#   runs_fisher               runs with at least one sample with the
#                             outcome, exposed against reference runs
#                             (Fisher's exact test)
#
# Depth is log10(depth + 1), the reads log10(reads).
#
# Usage: Rscript chemistry_model.R --samples <model.tsv>
#          --labels <labels.tsv> --out <dir> --quadrature <points>
# (<model.tsv>, <labels.tsv>: prepare.py model). Writes <dir>/
# chemistry_model.tsv (one row per model and term), chemistry_groups.tsv
# (the groups and their medians) and chemistry_model.txt (the printed
# fits, warnings included).

suppressPackageStartupMessages({
  library(lme4)
  library(sandwich)
  library(lmtest)
})
source("common.R")

load_samples <- function(path, term) {
  d <- read_tsv(path)
  d$outcome <- as.logical(d$outcome)
  d$recorded <- as.logical(d$recorded)
  d[[term]] <- d$exposed
  d$log_site_depth <- log10(d$depth + 1)
  d$log_reads <- log10(d$reads)
  d$run <- factor(d$run)
  d
}

groups_table <- function(d, lab, medians) {
  d$group <- ifelse(d$exposed == 1, lab$group_label, lab$reference)
  d$call <- ifelse(d$outcome, lab$outcome_label,
                   paste("not", lab$outcome_label))
  key <- interaction(d$group, d$call, sep = " | ", drop = TRUE)
  depth <- lab$depth_name
  do.call(rbind, lapply(split(d, key), function(g) {
    row <- data.frame(group = g$group[1], call = g$call[1],
                      samples = nrow(g), runs = length(unique(g$run)))
    names(row)[1:2] <- c(lab$property, lab$outcome_name)
    row[[paste0("median_", depth)]] <- median(g$depth)
    row[[paste0("range_", depth)]] <- paste(range(g$depth), collapse = "-")
    row[[paste0("median_", lab$reads)]] <- median(g$reads)
    for (m in medians)
      row[[paste0("median_", m)]] <- round(median(g[[m]]), 3)
    row
  }))
}

term_rows <- function(model, n, runs, est, se, lo, hi, p, method, note) {
  data.frame(model = model, term = names(est), samples = n, runs = runs,
             log_odds = signif(est, 4), se = signif(se, 4),
             odds_ratio = signif(exp(est), 4),
             or_ci95_low = signif(exp(lo), 4),
             or_ci95_high = signif(exp(hi), 4),
             p = signif(p, 3), interval = method,
             note = gsub("[\r\n\t]+", " ", note),
             row.names = NULL)
}

wald_rows <- function(model, fit, vc, n, runs, note = "") {
  ct <- coeftest(fit, vcov. = vc)
  est <- ct[, 1]; se <- ct[, 2]
  term_rows(model, n, runs, est, se, est - 1.96 * se, est + 1.96 * se,
            ct[, 4], "Wald", note)
}

fit_glm <- function(name, formula, d) {
  fit <- glm(formula, family = binomial, data = d)
  wald_rows(name, fit, vcov(fit), nrow(d), nlevels(droplevels(d$run)),
            if (fit$converged) "" else "did not converge")
}

fit_glm_cluster <- function(name, formula, d, lab) {
  fit <- glm(formula, family = binomial, data = d)
  vc <- vcovCL(fit, cluster = ~run, type = "HC1")
  exposed_runs <- length(unique(d$run[d$exposed == 1]))
  wald_rows(name, fit, vc, nrow(d), nlevels(droplevels(d$run)),
            sprintf("cluster-robust by run; few %s clusters (%d)",
                    lab$exposed_label, exposed_runs))
}

# Fit with every warning and message of lme4 kept, then try profile
# intervals; fall back to Wald intervals where profiling fails.
fit_glmm <- function(name, formula, d, log, points) {
  d <- droplevels(d)
  warn <- character()
  fit <- withCallingHandlers(
    glmer(formula, family = binomial, data = d, nAGQ = points,
          control = glmerControl(optimizer = "bobyqa",
                                 optCtrl = list(maxfun = 1e5))),
    warning = function(w) { warn <<- c(warn, conditionMessage(w))
                            invokeRestart("muffleWarning") },
    message = function(m) { warn <<- c(warn, conditionMessage(m))
                            invokeRestart("muffleMessage") })
  conv <- fit@optinfo$conv$lme4$messages
  # one line each: a warning may hold line breaks, which would split
  # the row of the table
  notes <- unique(trimws(gsub("[\r\n\t]+", " ",
                              c(warn, conv, if (isSingular(fit)) "singular fit"))))
  cat("\n=====", name, "=====\n", file = log, append = TRUE)
  capture.output(print(summary(fit)), file = log, append = TRUE)
  if (length(notes))
    cat("warnings:", notes, sep = "\n  ", file = log, append = TRUE)

  ct <- coef(summary(fit))
  est <- ct[, 1]; se <- ct[, 2]
  pci <- tryCatch(suppressWarnings(confint(fit, method = "profile",
                                           parm = "beta_")),
                  error = function(e) NULL)
  if (!is.null(pci) && all(is.finite(pci))) {
    lo <- pci[names(est), 1]; hi <- pci[names(est), 2]; method <- "profile"
  } else {
    lo <- est - 1.96 * se; hi <- est + 1.96 * se
    method <- "Wald (profile failed)"
  }
  sd_run <- attr(VarCorr(fit)$run, "stddev")
  note <- paste(c(sprintf("run SD %.2f (log-odds)", sd_run), notes),
                collapse = "; ")
  term_rows(name, nrow(d), nlevels(d$run), est, se, lo, hi, ct[, 4],
            method, note)
}

runs_fisher <- function(d, lab) {
  r <- aggregate(cbind(outcome, exposed) ~ run, data = d, FUN = max)
  tab <- table(factor(r$exposed, levels = c(1, 0)),
               factor(r$outcome > 0, levels = c(TRUE, FALSE)))
  ft <- fisher.test(tab)
  note <- sprintf("%s runs with a %s %d of %d, %s runs %d of %d",
                  lab$exposed_label, lab$outcome_noun,
                  tab[1, 1], sum(tab[1, ]), lab$reference, tab[2, 1],
                  sum(tab[2, ]))
  data.frame(model = "runs_fisher", term = lab$term, samples = nrow(d),
             runs = nrow(r), log_odds = signif(log(ft$estimate), 4), se = NA,
             odds_ratio = signif(ft$estimate, 4),
             or_ci95_low = signif(ft$conf.int[1], 4),
             or_ci95_high = signif(ft$conf.int[2], 4),
             p = signif(ft$p.value, 3),
             interval = "exact (conditional maximum likelihood)",
             note = note, row.names = NULL)
}

main <- function() {
  a <- arguments(c("samples", "labels", "out", "quadrature"))
  lab <- read_values(a$labels)
  term <- lab$term
  d <- load_samples(a$samples, term)
  medians <- setdiff(names(d), c("sample_id", "run", "outcome", "exposed",
                                 "recorded", "depth", "reads", term,
                                 "log_site_depth", "log_reads"))
  points <- as.integer(a$quadrature)
  log <- file.path(a$out, "chemistry_model.txt")
  cat(lab$outcome_label, " against ", term, ", depth and run\n",
      R.version.string, "; lme4 ", format(packageVersion("lme4")),
      "; sandwich ", format(packageVersion("sandwich")), "\n",
      sep = "", file = log)

  g <- groups_table(d, lab, medians)
  write_tsv(g, file.path(a$out, "chemistry_groups.tsv"))

  f_exposure <- reformulate(term, "outcome")
  f_depth <- reformulate(c(term, "log_site_depth"), "outcome")
  f_run <- reformulate(c(term, "log_site_depth", "(1 | run)"), "outcome")
  f_reads <- reformulate(c(term, "log_reads", "(1 | run)"), "outcome")
  out <- rbind(
    fit_glm("samples_independent", f_exposure, d),
    fit_glm("depth_adjusted", f_depth, d),
    fit_glm_cluster("depth_adjusted_cluster", f_depth, d, lab),
    fit_glmm("run_random_effect", f_run, d, log, points),
    fit_glmm(paste0("run_random_effect_", term, "_recorded"), f_run,
             d[d$recorded, ], log, points),
    fit_glmm("run_random_effect_reads", f_reads, d, log, points),
    runs_fisher(d, lab)
  )
  write_tsv(out, file.path(a$out, "chemistry_model.tsv"))
  cat("\n===== all models =====\n", file = log, append = TRUE)
  capture.output(print(out, row.names = FALSE), file = log, append = TRUE)
  print(out[, c("model", "term", "odds_ratio", "or_ci95_low", "or_ci95_high",
                "p", "interval", "note")], row.names = FALSE)
}

main()
