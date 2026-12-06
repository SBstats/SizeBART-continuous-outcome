#!/usr/bin/env Rscript
# =============================================================================
# 05 Computing time as n grows (Section 4). Friedman (sigma = 1), piecewise and additive
# (SNR 2) signals at n in {1000, 5000, 20000, 50000}, 20 replications; SizeBART, BART-50 and BART-200, standard
# schedule, one core, 1000 test points. Records wall time, test RMSE and the learned count.
#   Rscript 05-scaling/run_task.R <task>     task in 1..240 = (signal, n, replication)
# Output: output/scaling/<signal>_n<n>/r<rr>_<method>.rds
# =============================================================================
source((function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]
  file.path(dirname(normalizePath(sub("^--file=", "", f))), "..", "R", "common.R") })())
enter_sims_dir(); load_common()
P <- PROTOCOL$scaling
TK <- expand.grid(r = seq_len(P$reps), n = P$n, signal = P$signals, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
task <- as.integer(commandArgs(TRUE)[1]); if (is.na(task) || task < 1 || task > nrow(TK)) stop("task must be in 1..", nrow(TK), call. = FALSE)
tk <- TK[task, ]; n <- if (is_quick()) min(tk$n, 2000L) else tk$n
cell <- sprintf("%s_n%d", tk$signal, tk$n); od <- file.path(out_root(), "scaling", cell); tag <- result_tag("scaling")
d <- study_data("scaling", tk$signal, n, tk$r, sigma = if (tk$signal == "friedman") P$sigma else NA,
                snr = if (tk$signal == "friedman") NA else P$snr, n_test = P$n_test)
cat(sprintf("=== scaling | %s | replication %d | %s ===\n", cell, tk$r, format(Sys.time())))
set.seed(hash_seed("v5", "scaling", "order", cell, tk$r))
for (m in sample(P$methods)) {
  f <- file.path(od, sprintf("r%02d_%s.rds", tk$r, m)); if (done_file(f, tag)) next
  res <- run_method(m, d, seed = hash_seed("v5", "scaling", "fit", m, cell, tk$r))
  res$M_draws <- NULL
  save_result_atomic(c(res, list(tag = tag, cell = cell, signal = tk$signal, n = tk$n, replication = tk$r, data_seed = d$seed,
                                 meta = run_meta(study = "scaling"))), f)
  cat(sprintf("  %-9s RMSE %.4f M %6.1f %8.1f s\n", m, res$metrics[["rmse"]], res$M[["mean"]], res$wall))
}
cat(sprintf("=== task %d complete | %s ===\n", task, format(Sys.time())))
