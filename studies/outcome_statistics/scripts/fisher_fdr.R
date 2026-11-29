# Minority-allele shifts between two assemblies, with a Benjamini-Hochberg
# correction over families of positions.
#
# The table of tests (the consensus differences of the dip consensus
# evaluation) gives, at each position, the allele counts of the assembly
# of all reads (alleles_a) and of the assembly of the kept reads
# (alleles_b), the minority allele, and the p-value of Fisher's exact
# test it computed (shift_p): is the minority allele as frequent among the
# kept reads as among the left-out reads (all reads minus the kept ones,
# a negative count taken as 0)? Its q-value (shift_q) and call
# (shift_beyond_noise) are corrected over the main family.
#
# Here the p-values are computed again from the allele counts and
# corrected over every family of the dataset's definitions. The p-values
# must give back the stored ones, and the q-values and calls of the main
# family those of the table: an independent check of its correction.
#
# Usage: Rscript fisher_fdr.R --groups <groups.tsv> --settings <tests.tsv>
#          --out <dir> --alpha <level> --wider <level>
# (<groups.tsv>, <tests.tsv>: prepare.py tests). Writes <dir>/
# fisher_fdr_positions.tsv (one row per position of the main family) and
# fisher_fdr_summary.tsv (one row per family).

source("common.R")

BASES <- c("A", "C", "G", "T")

parse_alleles <- function(s) {
  # "A:701 C:4 G:265 T:0" -> matrix with columns A C G T
  m <- regmatches(s, gregexpr("[ACGT]:-?[0-9]+", s))
  t(vapply(m, function(x) {
    v <- setNames(as.numeric(sub(".*:", "", x)), sub(":.*", "", x))
    out <- unname(v[BASES])
    out[is.na(out)] <- 0
    out
  }, numeric(4), USE.NAMES = FALSE)) |> `colnames<-`(BASES)
}

shift_p <- function(kept, all_a, allele) {
  removed <- setNames(pmax(0, all_a - kept), BASES)
  k <- kept[allele]; kt <- sum(kept)
  r <- removed[allele]; rt <- sum(removed)
  if (kt == 0 || rt == 0) return(NA_real_)
  fisher.test(matrix(c(k, kt - k, r, rt - r), 2, byrow = TRUE))$p.value
}

recompute_p <- function(d) {
  a <- parse_alleles(d$alleles_a)
  b <- parse_alleles(d$alleles_b)
  vapply(seq_len(nrow(d)), function(i)
    shift_p(b[i, ], a[i, ], d$minority_allele[i]), numeric(1))
}

summarise_family <- function(name, d, in_family, subsets, alpha, wider) {
  f <- d[in_family & !is.na(d$p), ]
  q <- p.adjust(f$p, method = "BH")
  a <- format(alpha); w <- format(wider)
  row <- data.frame(family = name, positions_tested = nrow(f),
                    samples = length(unique(f$sample_id)))
  row[[paste0("raw_p_below_", a)]] <- sum(f$p < alpha)
  row[[paste0("bh_q_below_", a)]] <- sum(q < alpha)
  row[[paste0("bh_q_below_", w)]] <- sum(q < wider)
  for (s in subsets) {
    sub <- f[[paste0("subset_", s)]]
    row[[paste0(s, "_tested")]] <- sum(sub)
    row[[paste0(s, "_raw_p_below_", a)]] <- sum(f$p[sub] < alpha)
    row[[paste0(s, "_bh_q_below_", a)]] <- sum(q[sub] < alpha)
  }
  row[[paste0("largest_p_passing_bh_", a)]] <-
    if (any(q < alpha)) max(f$p[q < alpha]) else NA
  row
}

check_against_table <- function(d, main, alpha) {
  # the recomputed p-values must give back the stored ones (six significant
  # digits; SciPy and R may count a tied table as more extreme or not, so
  # a small difference is allowed)
  stored <- as.numeric(d$shift_p)
  same <- abs(d$p - stored) <= 1e-300 + 1e-4 * stored
  message("p agrees with the stored value at ", sum(same), " of ", nrow(d))
  if (sum(!same) > 0) {
    print(head(d[!same, c("sample_id", "segment", "pos_a", "class",
                          "shift_p", "p")], 20))
    stop("recomputed p-values differ from those of the table")
  }
  m <- d[main, ]
  q_r <- p.adjust(m$p, method = "BH")
  q_t <- as.numeric(m$shift_q)
  q_same <- abs(q_r - q_t) <= 1e-3 * q_r
  call_same <- (q_r < alpha) == (m$shift_beyond_noise == "True")
  message("main family: q agrees with the table at ", sum(q_same), " of ",
          nrow(m), ", the call at q < ", alpha, " at ", sum(call_same))
  if (sum(!q_same) > 0 || sum(!call_same) > 0) {
    print(head(m[!q_same | !call_same, c("sample_id", "segment", "pos_a",
                                         "class", "shift_q", "p")], 20))
    stop("the correction of the table differs from p.adjust")
  }
  if (any(!is.na(d$shift_q[!main])))
    stop("the table gives a q outside the main family")
}

main <- function() {
  a <- arguments(c("groups", "settings", "out", "alpha", "wider"))
  conf <- read_values(a$settings)
  alpha <- as.numeric(a$alpha); wider <- as.numeric(a$wider)
  d <- read_tsv(conf$table)
  groups <- read.delim(a$groups, sep = "\t", quote = "",
                       colClasses = "logical", check.names = FALSE)
  if (nrow(groups) != nrow(d)) stop("the groups do not match the table")
  d <- cbind(d, groups)
  d <- d[!is.na(d$shift_p), ]          # positions the table tested
  message("recomputing ", nrow(d), " Fisher tests")
  d$p <- recompute_p(d)

  families <- sub("^family_", "", grep("^family_", names(groups),
                                       value = TRUE))
  subsets <- sub("^subset_", "", grep("^subset_", names(groups),
                                      value = TRUE))
  main <- d[[paste0("family_", conf$main_family)]]
  check_against_table(d, main, alpha)

  summary <- do.call(rbind, lapply(families, function(f)
    summarise_family(f, d, d[[paste0("family_", f)]], subsets, alpha,
                     wider)))
  write_tsv(summary, file.path(a$out, "fisher_fdr_summary.tsv"))

  m <- d[main, ]
  m$q_bh <- p.adjust(m$p, method = "BH")
  out <- m[, strsplit(conf$positions, " ")[[1]]]
  out$p <- signif(m$p, 4)
  out$q_bh <- signif(m$q_bh, 4)
  out[[paste0("raw_p_below_", format(alpha))]] <- m$p < alpha
  out[[paste0("bh_q_below_", format(alpha))]] <- m$q_bh < alpha
  write_tsv(out, file.path(a$out, "fisher_fdr_positions.tsv"))
  print(summary, row.names = FALSE)
}

main()
