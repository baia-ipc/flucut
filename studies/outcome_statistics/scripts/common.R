# Reading and writing the tables of the statistics.

read_tsv <- function(path) {
  read.delim(path, sep = "\t", quote = "", na.strings = c("", "NA"),
             stringsAsFactors = FALSE, check.names = FALSE,
             comment.char = "")
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  message("written: ", path, " (", nrow(x), " rows)")
}

# A table of name and value (written by prepare.py) as a named list.
read_values <- function(path) {
  v <- read.delim(path, sep = "\t", quote = "", stringsAsFactors = FALSE,
                  colClasses = "character")
  setNames(as.list(v$value), v$name)
}

# The arguments of a script, by name: --name value.
arguments <- function(names) {
  a <- commandArgs(trailingOnly = TRUE)
  out <- list()
  for (n in names) {
    i <- match(paste0("--", n), a)
    if (is.na(i) || i == length(a)) stop("missing argument --", n)
    out[[n]] <- a[i + 1]
  }
  out
}
