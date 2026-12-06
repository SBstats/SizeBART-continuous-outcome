# =============================================================================
# Study 07 summaries: conv_report(list of conv_run() results) prints per-cell averages over data sets.
#   conv_tables(res) returns the data frames (f(x) diagnostics by length; count; chain table).
# =============================================================================
# f(x) diagnostics over all test points (stored either as f_diag or as the "all" row of by_region)
conv_fdiag <- function(z) if (!is.null(z$f_diag)) z$f_diag else z$by_region[z$by_region$region == "all", , drop = FALSE]
conv_tables <- function(res) {
  fd <- do.call(rbind, lapply(res, function(z) do.call(rbind, lapply(names(PROTOCOL_07$lengths), function(L)
    cbind(cell = z$cell, replication = z$replication, length = L, conv_fdiag(z[[L]])[, c("rmse_pooled", "rhat_median", "rhat_q90",
      "rhat_max", "frac_rhat_gt_1.01", "frac_rhat_gt_1.05", "ess_bulk_median", "ess_tail_median", "ess_tail_min",
      "mcse_over_sd_median", "chain_dev_over_sd_median", "chain_dev_over_sd_q90")])))))
  cnt <- do.call(rbind, lapply(res, function(z) do.call(rbind, lapply(names(PROTOCOL_07$lengths), function(L)
    data.frame(cell = z$cell, replication = z$replication, length = L, t(z[[L]]$count), sigma_rhat = z[[L]]$sigma[["rhat"]],
               sigma_ess_bulk = z[[L]]$sigma[["ess_bulk"]], check.names = FALSE)))))
  chn <- do.call(rbind, lapply(res, function(z) do.call(rbind, lapply(names(PROTOCOL_07$lengths), function(L)
    cbind(cell = z$cell, replication = z$replication, length = L,
          z[[L]]$chains[, setdiff(names(z[[L]]$chains), c("cover_all", "cover_support"))])))))
  svl <- do.call(rbind, lapply(res, function(z) { v <- z$vs_longest; if (!is.null(v$region)) v <- v[v$region == "all", setdiff(names(v), "region")]
    cbind(cell = z$cell, replication = z$replication, v) }))
  cun <- do.call(rbind, lapply(res, function(z) do.call(rbind, lapply(names(PROTOCOL_07$lengths), function(L)
    if (is.null(z[[L]]$count_unthinned)) NULL else
    data.frame(cell = z$cell, replication = z$replication, length = L, t(z[[L]]$count_unthinned), check.names = FALSE)))))
  list(f = fd, count = cnt, count_unthinned = cun, chains = chn, std_vs_long = svl)
}
conv_report <- function(res) {
  T <- conv_tables(res); op <- options(width = 200, digits = 3); on.exit(options(op))
  avg <- function(df, by, cols) stats::aggregate(df[cols], df[by], mean, na.rm = TRUE)
  cat("== f(x) over the test points: pooled RMSE of 4 dispersed chains and diagnostics ==\n")
  print(avg(T$f, c("cell", "length"), c("rmse_pooled", "rhat_median", "rhat_q90", "rhat_max", "frac_rhat_gt_1.01", "frac_rhat_gt_1.05",
                                        "ess_bulk_median", "ess_tail_median", "ess_tail_min", "mcse_over_sd_median",
                                        "chain_dev_over_sd_median", "chain_dev_over_sd_q90")), row.names = FALSE)
  cat("\n== count M_eff (pooled), empty-ensemble probability, sigma ==\n")
  print(avg(T$count, c("cell", "length"), c("rhat", "ess_bulk", "ess_tail", "mean", "mcse_mean", "q05", "q95", "mcse_q95",
                                           "P_empty", "mcse_P_empty", "sigma_rhat", "sigma_ess_bulk")), row.names = FALSE)
  if (!is.null(T$count_unthinned)) {
    cat("\n== count from the unthinned post-burn-in traces (NA: constant trace; empty_constant = share of data sets with a constant empty indicator) ==\n")
    print(avg(T$count_unthinned, c("cell", "length"), c("rhat", "ess_bulk", "ess_tail", "sweeps_per_chain", "P_empty", "rhat_P_empty",
                                                       "empty_constant", "q90", "P_above_q90")), row.names = FALSE)
  }
  cat("\n== per-chain means by start (averaged over data sets) ==\n")
  cc <- intersect(c("M_mean", "M_q05", "M_q95", "P_empty", "empty_switches", "upcrossings_q90", "P_above_q90", "wall"), names(T$chains))
  print(avg(T$chains, c("cell", "length", "chain", "init", "M_init"), cc), row.names = FALSE)
  cat("\n== shorter lengths vs the longest: |pooled mean difference| / longest-run sd, and sd ratio ==\n")
  print(avg(T$std_vs_long, c("cell", "length"), c("mean_diff_over_sd_median", "mean_diff_over_sd_q90", "sd_ratio_median")), row.names = FALSE)
  invisible(T)
}
