#!/usr/bin/env Rscript
# Progress of the studies (run from simulations/ after the arrays have left the queue):
#   Rscript slurm/check_progress.R                 # studies 01, 02, 04, 05 (07: 07-convergence/)
#   Rscript slurm/check_progress.R prediction      # one study
# Counts the expected result files of every array task and prints, per study, one resubmit line with the tasks that
# have a missing file, e.g.  sbatch --array=<ids> slurm/prediction.sbatch  (reruns skip the files already written).
source("R/common.R"); source("protocol.R")
root <- out_root(); P <- PROTOCOL
args <- commandArgs(TRUE); which_st <- if (length(args)) args else c("motivating", "prediction", "sensitivity", "scaling")
expected <- list(
  motivating = function() { R <- P$motivating$reps; lapply(seq_len(length(P$motivating$n) * R), function(t)
    file.path(root, "motivating", sprintf("n%d", P$motivating$n[(t - 1) %/% R + 1]), sprintf("r%03d.rds", (t - 1) %% R + 1))) },
  prediction = function() { Q <- P$prediction; R <- Q$reps; lapply(seq_len(2 * R), function(t) {
    fr <- t <= R; r <- if (fr) t else t - R; S <- if (fr) Q$friedman else Q$contrast
    unlist(lapply(seq_len(nrow(S)), function(i) { s <- S[i, ]
      cell <- if (fr) sprintf("friedman_n%d_s%.1f", s$n, s$sigma) else sprintf("%s_n%d_snr%g", s$signal, s$n, s$snr)
      f <- c(sprintf("r%03d_%s.rds", r, Q$methods), if (r <= Q$cv_reps) sprintf("r%03d_CV_Fix.rds", r),
             if (fr && r <= Q$equal_time$reps) as.vector(outer(Q$equal_time$budgets, Q$equal_time$methods, function(b, m) sprintf("r%03d_eqtime_%s_%s.rds", r, b, m))))
      file.path(root, "prediction", cell, f) })) }) },
  sensitivity = function() lapply(seq_len(P$sensitivity$reps), function(r) file.path(root, "sensitivity", sprintf("r%03d.rds", r))),
  scaling = function() { Q <- P$scaling; TK <- expand.grid(r = seq_len(Q$reps), n = Q$n, signal = Q$signals, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    lapply(seq_len(nrow(TK)), function(t) file.path(root, "scaling", sprintf("%s_n%d", TK$signal[t], TK$n[t]), sprintf("r%02d_%s.rds", TK$r[t], Q$methods))) })
compress <- function(ids) { if (!length(ids)) return(""); ids <- sort(unique(ids)); br <- c(0, which(diff(ids) != 1), length(ids))
  paste(vapply(seq_len(length(br) - 1), function(i) { a <- ids[br[i] + 1]; b <- ids[br[i + 1]]; if (a == b) as.character(a) else paste0(a, "-", b) }, ""), collapse = ",") }
for (st in which_st) {
  E <- expected[[st]](); have <- lapply(E, file.exists)
  nf <- sum(lengths(E)); nd <- sum(unlist(have)); bad <- which(!vapply(have, all, TRUE))
  tmp <- length(list.files(file.path(root, st), pattern = "[.]tmp", recursive = TRUE, all.files = TRUE))
  cat(sprintf("%-14s %6d / %6d files (%5.1f%%) | %4d of %4d tasks incomplete%s\n", st, nd, nf, 100 * nd / max(nf, 1), length(bad), length(E),
              if (tmp) sprintf(" | %d leftover temp files", tmp) else ""))
  if (length(bad)) cat(sprintf("   sbatch --array=%s slurm/%s.sbatch\n", compress(bad), st))
}
