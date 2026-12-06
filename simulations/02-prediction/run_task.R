#!/usr/bin/env Rscript
# =============================================================================
# 02 Prediction accuracy and computing time (Section 4). 18 settings: Friedman (p = 10; n 1500, 5000 x
# sigma 0.5, 1, 2; 1000 test points) and the piecewise, additive and localized signals (p = 20; n 1500, 5000 x SNR
# 2, 10; 2000 test points); 200 replications. Paired data, independent fit seeds, random method order.
# Methods: SizeBART, Fix-50, Fix-200, BART-50, BART-200; CV-Fix on the first 50 replications; equal-time arm
# (Friedman, first 50 replications): SizeBART, Fix-200 and BART-200 at 1/4, 1/2 and 1 x the BART-200 time.
#   Rscript 02-prediction/run_task.R <task>   (1..200: one Friedman replication over its 6 settings;
#                                              201..400: one replication of the 12 contrasting settings)
# Output: output/prediction/<setting>/r<rrr>_<method>.rds, r<rrr>_eqtime_<budget>_<method>.rds, r<rrr>_CV_Fix.rds
# =============================================================================
source((function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]
  file.path(dirname(normalizePath(sub("^--file=", "", f))), "..", "R", "common.R") })())
enter_sims_dir(); load_common()
P <- PROTOCOL$prediction; R <- P$reps
task <- as.integer(commandArgs(TRUE)[1]); if (is.na(task) || task < 1 || task > 2L * R) stop("task must be in 1..", 2L * R, call. = FALSE)
family <- if (task <= R) "friedman" else "contrast"; r <- if (task <= R) task else task - R
S <- if (family == "friedman") P$friedman else P$contrast
tag <- result_tag("prediction")
cat(sprintf("=== prediction | %s | replication %d | %s ===\n", family, r, format(Sys.time())))
for (i in seq_len(nrow(S))) {
  s <- S[i, ]; signal <- if (family == "friedman") "friedman" else s$signal
  cell <- if (family == "friedman") sprintf("friedman_n%d_s%.1f", s$n, s$sigma) else sprintf("%s_n%d_snr%g", signal, s$n, s$snr)
  od <- file.path(out_root(), "prediction", cell)
  d <- study_data("prediction", signal, s$n, r, sigma = s$sigma %||% NA, snr = s$snr %||% NA, n_test = P$n_test[[family]])
  extra <- list(tag = tag, cell = cell, signal = signal, n = s$n, sigma = d$sigma, snr = s$snr %||% NA, replication = r,
                data_seed = d$seed, meta = run_meta(study = "prediction"))
  key <- c(cell, r)
  set.seed(hash_seed("v5", "prediction", "order", key))
  for (m in sample(P$methods)) {
    f <- file.path(od, sprintf("r%03d_%s.rds", r, m)); if (done_file(f, tag)) next
    res <- run_method(m, d, seed = hash_seed("v5", "prediction", "fit", m, key))
    save_result_atomic(c(res, extra), f)
    cat(sprintf("  [%s] %-9s RMSE %.4f M %6.1f %7.1f s\n", cell, m, res$metrics[["rmse"]], res$M[["mean"]], res$wall))
  }
  if (r <= P$cv_reps) {
    f <- file.path(od, sprintf("r%03d_CV_Fix.rds", r))
    if (!done_file(f, tag)) save_result_atomic(c(run_cv_fix(d, seed = hash_seed("v5", "prediction", "cv", key)), extra), f)
  }
  if (family == "friedman" && r <= P$equal_time$reps) {
    for (b in P$equal_time$budgets) for (m in P$equal_time$methods) {
      f <- file.path(od, sprintf("r%03d_eqtime_%s_%s.rds", r, b, m)); if (done_file(f, tag)) next
      sw <- if (is_quick()) 120L else eq_sweeps(s$n, s$sigma, b, m)
      res <- run_method(m, d, seed = hash_seed("v5", "prediction", "eqtime", b, m, key), sweeps = sw); res$budget <- b
      save_result_atomic(c(res, extra), f)
    }
  }
}
cat(sprintf("=== task %d complete | %s ===\n", task, format(Sys.time())))
