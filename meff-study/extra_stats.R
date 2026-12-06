#!/usr/bin/env Rscript
# Supplementary numbers for the manuscript text (counts in trees, RMSE(k) curves, Monte Carlo SEs across data sets).
# From meff-study/:  Rscript extra_stats.R   -> results/extra_stats.txt
f <- sort(Sys.glob(file.path(Sys.getenv("MEFF_OUT_ROOT", "output"), "*", "r*.rds"))); R <- lapply(f, readRDS)
sig <- c("friedman", "piecewise", "additive"); mse <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
ms <- function(x) sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), mse(x))
sink("results/extra_stats.txt")
for (s in sig) {
  L <- R[sapply(R, `[[`, "signal") == s]; cat("=====", s, "(", length(L), "data sets ) =====\n")
  ref <- t(sapply(L, function(z) z$lengths$x20$count[c("mean", "sd", "q05", "q50", "q95", "P_empty")]))
  cat("reference count (20x pooled), mean over data sets:\n"); print(round(colMeans(ref), 2))
  for (Ln in c("x1", "x5")) {
    ch <- do.call(rbind, lapply(L, function(z) cbind(z$lengths[[Ln]]$chains, ref_mean = z$lengths$x20$count[["mean"]], ref_q95 = z$lengths$x20$count[["q95"]],
                                                     bart = mean(z$bart$seeds$rmse), ref_rmse = z$lengths$x20$pooled[["rmse"]])))
    cat(sprintf("[%s single chains, n = %d] |mean count - ref| trees: median %.2f, q90 %.2f, max %.2f | |q95 - ref q95| trees median %.1f, max %.1f\n", Ln, nrow(ch),
        median(abs(ch$M_mean - ch$ref_mean)), quantile(abs(ch$M_mean - ch$ref_mean), 0.9), max(abs(ch$M_mean - ch$ref_mean)),
        median(abs(ch$M_q95 - ch$ref_q95)), max(abs(ch$M_q95 - ch$ref_q95))))
    cat(sprintf("   f error vs ref (sd units): median %.3f, q90 %.3f | count-mean error (sd units): median %.3f, q90 %.3f\n",
        median(ch$f_err_ref_median), quantile(ch$f_err_ref_median, 0.9), median(ch$M_err_ref), quantile(ch$M_err_ref, 0.9)))
    cat(sprintf("   single-chain RMSE / ref RMSE: mean %s, max %.3f | / BART-200 single: mean %s, max %.3f | lpd - BART lpd mean %s\n",
        ms(ch$rmse / ch$ref_rmse), max(ch$rmse / ch$ref_rmse), ms(ch$rmse / ch$bart), max(ch$rmse / ch$bart),
        ms(ch$lpd - rep(sapply(L, function(z) mean(z$bart$seeds$lpd)), each = 4))))
  }
  per <- t(sapply(L, function(z) { s1 <- z$lengths$x1
    c(M_range = s1$chain_spread[["M_chain_range"]], rmse_range_rel = s1$chain_spread[["rmse_chain_range"]] / z$lengths$x20$pooled[["rmse"]],
      cor_M_rmse = suppressWarnings(cor(s1$chains$M_mean, s1$chains$rmse)),
      fsd_ts = s1$chain_spread[["f_chain_sd_over_refsd"]], fsd_bart = z$bart$spread[["f_chain_sd_over_refsd"]],
      var_share = z$lengths$x20$var_share[["median"]], size_net = z$fixed$size[["size_sd_net_median"]], mc_fixed = z$fixed$size[["mc_sd_single_fit_median"]],
      rmse_range_in = z$fixed$size[["rmse_range_in"]] / z$lengths$x20$pooled[["rmse"]], mix_err = z$fixed$size[["mixture_err_ref_median"]],
      ess_M_1x = z$lengths$x1$mix["M", "ess_bulk"], ess_f_1x = z$lengths$x1$mix["f_median", "ess_bulk"],
      rhat_M_1x = z$lengths$x1$mix["M", "rhat"], rhat_M_20x = z$lengths$x20$mix["M", "rhat"],
      rhat_lpt_20x = z$lengths$x20$mix["leaves_per_tree", "rhat"], rhat_f_1x = z$lengths$x1$mix["f_median", "rhat"],
      bart_rmse = mean(z$bart$seeds$rmse), ts_rmse = mean(z$lengths$x1$chains$rmse), ref_rmse = z$lengths$x20$pooled[["rmse"]],
      bart_pooled = z$bart$spread[["rmse_pooled"]], ts_pooled1x = z$lengths$x1$pooled[["rmse"]]) }))
  cat("per data set, mean (MCSE):\n"); print(noquote(apply(per, 2, ms)))
  cat("range of chain-mean counts at 1x (trees): median", median(per[, "M_range"]), "max", max(per[, "M_range"]), "\n")
  rk <- do.call(rbind, lapply(L, function(z) data.frame(k = z$fixed$rmse_avg$k, rel = z$fixed$rmse_avg$rmse_avg / z$lengths$x20$pooled[["rmse"]], seedsd = z$fixed$rmse_avg$rmse_seed_sd / z$lengths$x20$pooled[["rmse"]])))
  cat("RMSE(k) of 3-seed-averaged fixed fits / reference RMSE (mean over data sets; seed sd / ref):\n")
  print(round(do.call(rbind, lapply(split(rk, rk$k), function(x) c(k = x$k[1], rel = mean(x$rel), mcse = mse(x$rel), seedsd = mean(x$seedsd)))), 3))
  cat("bracket k_lo-k_hi:", paste(unique(sapply(L, function(z) paste(z$fixed$size[["k_lo"]], z$fixed$size[["k_hi"]], sep = "-"))), collapse = ", "), "\n")
  run <- do.call(rbind, lapply(L, function(z) cbind(z$lengths$x1$running, ref = z$lengths$x20$pooled[["rmse"]])))
  cat("running estimates at 1x (mean over chains and data sets): s, rmse/ref, f err, count err\n")
  print(round(do.call(rbind, lapply(split(run, run$s), function(x) c(s = x$s[1], rmse_rel = mean(x$rmse / x$ref), f_err = median(x$f_err_ref_median), M_err = median(x$M_err_ref)))), 3))
  wall <- t(sapply(L, function(z) c(ts_1x = mean(z$lengths$x1$chains$wall), bart = mean(z$bart$seeds$wall))))
  cat("wall s per chain: TS 1x", round(colMeans(wall), 1), "\n\n")
}
sink(); cat(readLines("results/extra_stats.txt"), sep = "\n")
