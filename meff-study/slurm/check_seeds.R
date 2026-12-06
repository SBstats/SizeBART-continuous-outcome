#!/usr/bin/env Rscript
# Every data set and every fit of the count-mixing study gets its own seed. From meff-study/:  Rscript slurm/check_seeds.R
for (f in c("protocol.R", "R/helpers.R")) sys.source(f, envir = globalenv())
P <- PROTOCOL; s <- character(0)
for (t in seq_len(P$n_tasks)) {
  tc <- task_cell(t); cc <- tc$cell; r <- tc$r; cell <- cell_name(cc)
  key <- c(cc$signal, cc$n, if (is.na(cc$sigma)) paste0("snr", cc$snr) else paste0("s", cc$sigma), r)
  s <- c(s, data = hash_seed("v5", P$stream, "data", key), test = hash_seed("v5", P$stream, "test", key))
  fit <- function(...) hash_seed("v5", P$stream, "fit", cell, r, ...)
  for (L in names(P$lengths)) for (k in seq_along(P$chains)) s <- c(s, fit("chain", L, k))
  for (k in P$k_grid) for (j in seq_len(P$k_seeds)) s <- c(s, fit("fixed", k, j))
  for (j in seq_len(P$bart_seeds)) s <- c(s, fit("bart200", j))
}
if (anyDuplicated(s)) stop("[check_seeds] duplicated seeds: ", sum(duplicated(s)), call. = FALSE)
cat("[check_seeds] ok:", length(s), "distinct seeds\n")
