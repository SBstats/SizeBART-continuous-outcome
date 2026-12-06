#!/usr/bin/env Rscript
# =============================================================================
# 01 Motivating example (Sections 1-2, Appendix A). Data from the sum of ten generating trees (p = 5, sigma = 1),
# n in {1000, 3000}, 200 replications. Each data set is fitted by BART (dbarts) with M in PROTOCOL$motivating$bart_M
# trees and by SizeBART. Test error on one fixed grid of 2000 points shared by every replication, so that the
# integrated squared bias and variance of the posterior mean can be computed across replications.
#   Rscript 01-motivating/run_task.R <task>      task in 1..400: task = (n index - 1) * 200 + replication
# Output: output/motivating/n<n>/r<rrr>.rds (all methods of one data set)
# =============================================================================
source((function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]
  file.path(dirname(normalizePath(sub("^--file=", "", f))), "..", "R", "common.R") })())
enter_sims_dir(); load_common()
P <- PROTOCOL$motivating; R <- P$reps
task <- as.integer(commandArgs(TRUE)[1])
if (is.na(task) || task < 1 || task > length(P$n) * R) stop("task must be in 1..", length(P$n) * R, call. = FALSE)
n <- P$n[(task - 1L) %/% R + 1L]; r <- (task - 1L) %% R + 1L
tag <- result_tag("motivating"); f_out <- file.path(out_root(), "motivating", sprintf("n%d", n), sprintf("r%03d.rds", r))
if (done_file(f_out, tag)) { cat("already done:", f_out, "\n"); quit(save = "no") }
d <- study_data("motivating", "motivating", n, r, sigma = P$sigma, Xt = motiv_test_grid())
methods <- c(paste0("BART_", P$bart_M), P$methods_ts)
set.seed(hash_seed("v5", "motivating", "order", n, r)); methods <- sample(methods)   # random order within a data set
cat(sprintf("=== motivating | n %d | replication %d | %s ===\n", n, r, format(Sys.time())))
fits <- list()
for (m in methods) {
  fits[[m]] <- run_method(m, d, seed = hash_seed("v5", "motivating", "fit", m, n, r), keep_point = TRUE)
  fits[[m]]$point$sd <- NULL                    # the posterior mean is enough for the bias-variance decomposition
  cat(sprintf("  %-9s RMSE %.4f M %6.1f %7.1f s\n", m, fits[[m]]$metrics[["rmse"]],
              fits[[m]]$M[["mean"]], fits[[m]]$wall))
}
save_result_atomic(list(tag = tag, n = n, replication = r, sigma = P$sigma, data_seed = d$seed, fits = fits,
                        meta = run_meta(study = "motivating")), f_out)
cat(sprintf("=== task %d complete | %s ===\n", task, format(Sys.time())))
