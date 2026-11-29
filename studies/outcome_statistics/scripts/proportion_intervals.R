# Exact (Clopper-Pearson) 95% confidence intervals of proportions over
# samples, with a second interval in which whole runs are resampled.
#
# The Clopper-Pearson interval treats the samples as independent. Samples
# of one sequencing run are not, so each row also gives a percentile
# bootstrap interval over runs: the runs of the denominator are drawn with
# replacement and the proportion computed over their samples. Where every
# or no sample has the outcome, resampling cannot move the proportion and
# that interval is left empty.
#
# Usage: Rscript proportion_intervals.R --samples <proportions.tsv>
#          --out <proportion_intervals.tsv> --resamples <n> --seed <seed>
# (<proportions.tsv>: prepare.py proportions)

source("common.R")

clopper_pearson <- function(x, n) {
  as.numeric(binom.test(x, n, conf.level = 0.95)$conf.int)
}

run_resampled <- function(event, run, resamples, seed) {
  x <- tapply(event, run, sum)
  n <- tapply(event, run, length)
  if (sum(x) == 0 || sum(x) == sum(n)) return(c(NA, NA))
  set.seed(seed)
  k <- length(x)
  p <- replicate(resamples, {
    i <- sample.int(k, k, replace = TRUE)
    sum(x[i]) / sum(n[i])
  })
  as.numeric(quantile(p, c(0.025, 0.975), type = 7))
}

proportion_row <- function(d, resamples, seed) {
  event <- d$event
  x <- sum(event); n <- length(event)
  cp <- clopper_pearson(x, n)
  rr <- run_resampled(event, d$run, resamples, seed)
  data.frame(
    proportion = d$proportion[1], numerator = x, denominator = n,
    percent = round(100 * x / n, 1),
    ci95_low = round(100 * cp[1], 1), ci95_high = round(100 * cp[2], 1),
    ci95_low_runs_resampled = round(100 * rr[1], 1),
    ci95_high_runs_resampled = round(100 * rr[2], 1),
    runs_in_denominator = length(unique(d$run)),
    runs_with_outcome = length(unique(d$run[event])),
    numerator_is = d$numerator_is[1], denominator_is = d$denominator_is[1],
    source = d$source[1]
  )
}

main <- function() {
  a <- arguments(c("samples", "out", "resamples", "seed"))
  s <- read_tsv(a$samples)
  s$event <- as.logical(s$event)
  parts <- split(s, s$index)
  parts <- parts[order(as.integer(names(parts)))]
  out <- do.call(rbind, lapply(parts, proportion_row,
                               as.integer(a$resamples), as.integer(a$seed)))
  write_tsv(out, a$out)
  print(out[, 1:10], row.names = FALSE)
}

main()
