#!/usr/bin/env Rscript
# Seeds of studies 01, 02, 04 and 05 (run from simulations/): every data and test seed is distinct within and across
# studies.
source("R/common.R"); source("protocol.R")
seeds <- list(); add <- function(study, key) for (s in c("data", "test")) seeds[[length(seeds) + 1]] <<- c(study, s, hash_seed("v5", study, s, key))
P <- PROTOCOL
for (n in P$motivating$n) for (r in seq_len(P$motivating$reps)) add("motivating", c("motivating", n, "s1", r))
for (i in seq_len(nrow(P$prediction$friedman))) for (r in seq_len(P$prediction$reps)) { s <- P$prediction$friedman[i, ]; add("prediction", c("friedman", s$n, paste0("s", s$sigma), r)) }
for (i in seq_len(nrow(P$prediction$contrast))) for (r in seq_len(P$prediction$reps)) { s <- P$prediction$contrast[i, ]; add("prediction", c(s$signal, s$n, paste0("snr", s$snr), r)) }
for (r in seq_len(P$sensitivity$reps)) add("sensitivity", c("friedman", 1500, "s1", r))
for (sg in P$scaling$signals) for (n in P$scaling$n) for (r in seq_len(P$scaling$reps))
  add("scaling", c(sg, n, if (sg == "friedman") "s1" else "snr2", r))
S <- do.call(rbind, seeds); v <- as.integer(S[, 3])
cat(sprintf("[check_seeds] %d data / test seeds of studies 01, 02, 04 and 05\n", length(v)))
dup <- v[duplicated(v)]
if (length(dup)) stop("[check_seeds] duplicated seeds: ", paste(head(unique(dup)), collapse = ", "), call. = FALSE)
cat("[check_seeds] OK: all distinct\n")
