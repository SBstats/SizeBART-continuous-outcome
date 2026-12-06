#!/usr/bin/env Rscript
# =============================================================================
# 04 Prior sensitivity and truncation (Section 4, Appendix D). Friedman, n = 1500, sigma = 1, 500 paired data sets:
# every configuration of replication r is fitted to the same data. One at a time from the default (a, b) = (1, 5),
# c = 1, M_max = 200: inclusion prior (a, b) in {0.5, 1, 2, 5}^2; leaf scale c in {0.25, 1, 4, 16}; M_max in
# {50, 100, 200, 500} and 1000 (first 100 data sets). Per configuration: the standard fit (test RMSE and
# time) and a separate 1000 + 25000 sweep chain on the same data for the count summaries.
#   Rscript 04-sensitivity/run_task.R <replication>     (1..500)
# Output: output/sensitivity/r<rrr>.rds (all configurations of one data set)
# =============================================================================
source((function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]
  file.path(dirname(normalizePath(sub("^--file=", "", f))), "..", "R", "common.R") })())
enter_sims_dir(); load_common()
P <- PROTOCOL$sensitivity
r <- as.integer(commandArgs(TRUE)[1]); if (is.na(r) || r < 1 || r > P$reps) stop("replication must be in 1..", P$reps, call. = FALSE)
cf <- P$configs; if (r > P$mmax1000_reps) cf <- cf[cf$M_max != 1000L, ]
cf$id <- sprintf("%s_a%g_b%g_c%g_M%d", cf$substudy, cf$a, cf$b, cf$c, cf$M_max)
cf <- cf[!duplicated(cf[, c("a", "b", "c", "M_max")]), ]       # the default configuration is fitted once
tag <- result_tag("sensitivity"); f_out <- file.path(out_root(), "sensitivity", sprintf("r%03d.rds", r))
part <- sub("[.]rds$", "_partial.rds", f_out)                    # finished configurations survive a time-out
if (done_file(f_out, tag)) { cat("already done\n"); quit(save = "no") }
fits <- if (file.exists(part)) { x <- readRDS(part); if (identical(x$tag, tag)) x$fits else list() } else list()
d <- study_data("sensitivity", "friedman", P$n, r, sigma = P$sigma, n_test = 1000L)
long <- if (is_quick()) quick_schedule() else P$long
cat(sprintf("=== sensitivity | replication %d | %d configurations | %s ===\n", r, nrow(cf), format(Sys.time())))
for (i in seq_len(nrow(cf))) {
  k <- cf[i, ]; if (!is.null(fits[[k$id]])) next
  seed <- hash_seed("v5", "sensitivity", "fit", k$id, r)
  args <- list(M.max = k$M_max, a.theta = k$a, b.theta = k$b, leaf.scale = k$c)
  res <- summarise_fit(do.call(fit_ts, c(list(d, seed), args)), d)
  dl <- list(X = d$X, y = d$y, Xt = NULL)
  lc <- do.call(fit_ts, c(list(dl, hash_seed("v5", "sensitivity", "long", k$id, r), schedule = long), args))
  res$count_long <- c(lc$M, ess = lc$ess_M, wall = lc$wall); res$f_draws <- NULL
  res$config <- k; fits[[k$id]] <- res
  save_result_atomic(list(tag = tag, fits = fits), part)
  cat(sprintf("  %-32s RMSE %.4f M %6.1f (long %6.1f) %6.1f s\n", k$id, res$metrics[["rmse"]],
              res$M[["mean"]], lc$M[["mean"]], res$wall))
}
save_result_atomic(list(tag = tag, replication = r, data_seed = d$seed, fits = fits, meta = run_meta(study = "sensitivity")), f_out)
unlink(part)
cat(sprintf("=== replication %d complete | %s ===\n", r, format(Sys.time())))
