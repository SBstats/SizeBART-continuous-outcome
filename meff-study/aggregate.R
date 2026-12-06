#!/usr/bin/env Rscript
# =============================================================================
# Aggregate the count-mixing study (run locally after downloading output/, or on the cluster). From meff-study/:
#   Rscript aggregate.R                 (MEFF_OUT_ROOT=<dir> to read another output folder)
# Output (results/):
#   table_mixing.csv       purpose (1): how well the count mixes, by signal and chain length
#   table_prediction.csv   purpose (2): what the slow count mixing does to f and to the predictions
#   summary.txt            both tables, rounded, with the definitions
#   fig_error_vs_reference.png  single chains: error against the reference for f(x) and for the count (1x, 5x)
#   fig_size_flatness.png       RMSE of E[f | M = k] (3 seeds averaged) relative to BART-200, with the count posterior
#   fig_traces.png              one data set per signal: count traces (4 dispersed starts) and running RMSE, 1x
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd() })()
setwd(here)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
sys.source("protocol.R", envir = globalenv()); `%||%` <- function(a, b) if (is.null(a)) b else a
src <- Sys.getenv("MEFF_OUT_ROOT", "output"); res_dir <- "results"; dir.create(res_dir, showWarnings = FALSE)
files <- sort(Sys.glob(file.path(src, "*", "r*.rds")))
if (!length(files)) stop("no result files in ", src, call. = FALSE)
R <- lapply(files, readRDS)
cat(sprintf("%d result files (%s)\n", length(R), paste(names(table(vapply(R, `[[`, "", "cell"))), table(vapply(R, `[[`, "", "cell")), collapse = ", ")))
sig_lab <- c(friedman = "Friedman", piecewise = "Piecewise", additive = "Additive")
med <- function(x) stats::median(x, na.rm = TRUE)
Lnames <- c("x1", "x5", "x20"); Llab <- c(x1 = "1x (standard)", x5 = "5x", x20 = "20x")

# ---- purpose (1): mixing of the count, next to f, sigma and leaves per tree ----
mix_rows <- do.call(rbind, lapply(R, function(z) do.call(rbind, lapply(Lnames, function(L) { s <- z$lengths[[L]]; m <- s$mix
  data.frame(signal = z$signal, rep = z$replication, length = L,
             rhat_M = m["M", "rhat"], ess_bulk_M = m["M", "ess_bulk"], ess_tail_M = m["M", "ess_tail"],
             sweeps_per_ess_M = s$count_unthinned[["sweeps_per_ess"]],
             M_chain_range = s$chain_spread[["M_chain_range"]], TV_chain_pooled = mean(s$chains$TV_pooled),
             rhat_f_median = m["f_median", "rhat"], rhat_f_q90 = m["f_q90", "rhat"], ess_bulk_f_median = m["f_median", "ess_bulk"],
             rhat_sigma = m["sigma", "rhat"], rhat_leaves_per_tree = m["leaves_per_tree", "rhat"], rhat_leaves = m["leaves", "rhat"],
             M_mean = s$count[["mean"]]) }))))
tab1 <- do.call(rbind, lapply(split(mix_rows, list(mix_rows$signal, mix_rows$length), drop = TRUE), function(x) {
  num <- vapply(x[, -(1:3)], med, 0)
  data.frame(signal = x$signal[1], length = x$length[1], n_data_sets = nrow(x), t(num),
             frac_rhat_M_gt_1.01 = mean(x$rhat_M > 1.01, na.rm = TRUE), frac_rhat_M_gt_1.05 = mean(x$rhat_M > 1.05, na.rm = TRUE),
             frac_rhat_f_gt_1.05 = mean(x$rhat_f_median > 1.05, na.rm = TRUE)) }))
tab1 <- tab1[order(match(tab1$signal, names(sig_lab)), match(tab1$length, Lnames)), ]
utils::write.csv(tab1, file.path(res_dir, "table_mixing.csv"), row.names = FALSE)

# ---- purpose (2): effect on f and on prediction ----
chain_rows <- do.call(rbind, lapply(R, function(z) do.call(rbind, lapply(c("x1", "x5"), function(L) {
  cbind(signal = z$signal, rep = z$replication, length = L, z$lengths[[L]]$chains,
        bart_rmse = mean(z$bart$seeds$rmse), bart_lpd = mean(z$bart$seeds$lpd)) }))))
pred_rows <- do.call(rbind, lapply(R, function(z) { s1 <- z$lengths$x1; fx <- z$fixed$size; b <- z$bart
  data.frame(signal = z$signal, rep = z$replication,
             f_err_single = med(s1$chains$f_err_ref_median), M_err_single = med(s1$chains$M_err_ref),
             Mq95_err_single = med(s1$chains$q95_err_ref), TV_ref_single = med(s1$chains$TV_ref),
             rmse_ts_single = mean(s1$chains$rmse), rmse_ts_pooled = s1$pooled[["rmse"]], rmse_ts_ref = z$lengths$x20$pooled[["rmse"]],
             rmse_bart_single = mean(b$seeds$rmse), rmse_bart_pooled = b$spread[["rmse_pooled"]],
             rmse_chain_range_rel = s1$chain_spread[["rmse_chain_range"]] / mean(b$seeds$rmse),
             lpd_ts_single = mean(s1$chains$lpd), lpd_bart_single = mean(b$seeds$lpd),
             f_chain_sd_ts = s1$chain_spread[["f_chain_sd_over_refsd"]], f_chain_sd_bart = b$spread[["f_chain_sd_over_refsd"]],
             rhat_f_bart = b$spread[["rhat_f_median"]],
             var_share = z$lengths$x20$var_share[["median"]], var_share_q90 = z$lengths$x20$var_share[["q90"]],
             size_sd_net = fx[["size_sd_net_median"]], size_sd_net_q90 = fx[["size_sd_net_q90"]], mc_sd_fixed = fx[["mc_sd_single_fit_median"]],
             k_lo = fx[["k_lo"]], k_hi = fx[["k_hi"]], rmse_range_in_rel = fx[["rmse_range_in"]] / z$lengths$x20$pooled[["rmse"]],
             mixture_err_ref = fx[["mixture_err_ref_median"]]) }))
tab2 <- do.call(rbind, lapply(split(pred_rows, pred_rows$signal), function(x)
  data.frame(signal = x$signal[1], n_data_sets = nrow(x), t(vapply(x[, -(1:2)], med, 0)),
             frac_ts_single_better_than_bart_single = mean(x$rmse_ts_single < x$rmse_bart_single))))
tab2 <- tab2[order(match(tab2$signal, names(sig_lab))), ]
utils::write.csv(tab2, file.path(res_dir, "table_prediction.csv"), row.names = FALSE)

sink(file.path(res_dir, "summary.txt"))
cat("Count-mixing study  ", format(Sys.time()), " | protocol", PROTOCOL$version, "| files", length(R), "\n")
cat("code versions:", paste(unique(vapply(R, function(z) z$meta$code_version %||% NA_character_, "")), collapse = ", "), "\n\n")
cat("PURPOSE 1 - mixing (medians over data sets; 4 dispersed chains x 1000 draws):\n")
cat("  rhat_* rank-normalized split-Rhat; ess_* from the stored draws; sweeps_per_ess_M from the unthinned post-burn-in count trace;\n")
cat("  M_chain_range = max - min of the chain means of M; TV_chain_pooled = mean TV distance of a chain's count pmf from the pooled pmf\n")
op <- options(width = 250); print(format(tab1, digits = 3), row.names = FALSE)
cat("\nPURPOSE 2 - predictions (medians over data sets; single chains at the standard length 1x unless stated):\n")
cat("  *_err_single: |single-chain estimate - reference| / reference posterior sd (f: median over test points; M: of the mean and the 95% quantile);\n")
cat("  reference = 4 pooled chains at 20x. f_chain_sd_*: sd across 4 chains / seeds of E[f(x)] over reference sd (median over x).\n")
cat("  var_share: share of the posterior variance of f(x) explained by count deciles (20x pooled draws).\n")
cat("  size_sd_net: sd of E[f(x) | M = k] over the grid sizes bracketing the reference central 90% of M, net of the Monte Carlo error\n")
cat("  of the fits (3 seeds), over the reference sd; mc_sd_fixed: Monte Carlo sd of a single fixed-size fit, same units.\n")
cat("  rmse_range_in_rel: range of RMSE(k) of the 3-seed-averaged fits over those sizes / reference RMSE.\n")
cat("  mixture_err_ref: E[f|Y] rebuilt from the fixed-size fits with the reference count weights vs the reference mean (sd units).\n")
print(format(tab2, digits = 3), row.names = FALSE); options(op)
sink(); cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")

# ---- figures ----
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; AQUA <- "#1baf7a"; GREY <- "#8a8984"
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
savefig <- function(g, f, w, h) ggsave(file.path(res_dir, f), g, width = w, height = h, dpi = 200, bg = "white", device = grDevices::png)

# A: single-chain error against the reference, f versus the count
eA <- rbind(data.frame(chain_rows[, c("signal", "length")], quantity = "f(x), posterior mean", err = chain_rows$f_err_ref_median),
            data.frame(chain_rows[, c("signal", "length")], quantity = "Count, posterior mean", err = chain_rows$M_err_ref),
            data.frame(chain_rows[, c("signal", "length")], quantity = "Count, 95% quantile", err = chain_rows$q95_err_ref))
eA$signal <- factor(sig_lab[eA$signal], sig_lab); eA$length <- factor(Llab[eA$length], Llab[c("x1", "x5")])
eA$quantity <- factor(eA$quantity, c("f(x), posterior mean", "Count, posterior mean", "Count, 95% quantile"))
gA <- ggplot(eA, aes(length, pmax(err, 1e-3), colour = quantity)) +
  geom_boxplot(outlier.size = 0.6, width = 0.6, position = position_dodge(0.75)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) + facet_wrap(~signal, nrow = 1) +
  scale_colour_manual(NULL, values = c(BLUE, ORANGE, AQUA)) +
  labs(x = "Chain length", y = "|single chain - reference| / reference posterior sd") + th
savefig(gA, "fig_error_vs_reference.png", 8, 3.4)

# B: RMSE of E[f | M = k] relative to BART-200, with the reference count posterior
rk <- do.call(rbind, lapply(R, function(z) data.frame(signal = z$signal, rep = z$replication, k = z$fixed$rmse_avg$k,
                                                        rel = z$fixed$rmse_avg$rmse_avg / mean(z$bart$seeds$rmse))))
rkS <- do.call(rbind, lapply(split(rk, list(rk$signal, rk$k), drop = TRUE), function(x)
  data.frame(signal = x$signal[1], k = x$k[1], med = med(x$rel), lo = stats::quantile(x$rel, 0.25), hi = stats::quantile(x$rel, 0.75))))
tsS <- do.call(rbind, lapply(split(pred_rows, pred_rows$signal), function(x) data.frame(signal = x$signal[1],
  k = med(vapply(R[vapply(R, `[[`, "", "signal") == x$signal[1]], function(z) max(z$lengths$x20$count[["mean"]], 1), 0)),
  med = med(x$rmse_ts_single / x$rmse_bart_single), lo = stats::quantile(x$rmse_ts_single / x$rmse_bart_single, 0.25),
  hi = stats::quantile(x$rmse_ts_single / x$rmse_bart_single, 0.75))))
pm <- do.call(rbind, lapply(split(R, vapply(R, `[[`, "", "signal")), function(L) {
  len <- max(vapply(L, function(z) length(z$lengths$x20$pmf), 0L))
  p <- rowMeans(vapply(L, function(z) c(z$lengths$x20$pmf, rep(0, len - length(z$lengths$x20$pmf))), numeric(len)))
  data.frame(signal = L[[1]]$signal, k = seq_len(len) - 1L, p = p) }))
pm <- pm[pm$k >= 1 & pm$p > 0, ]
xl <- c(0.8, 230)
panelB <- function(s) {
  top <- ggplot(rkS[rkS$signal == s, ], aes(k, med)) +
    geom_hline(aes(yintercept = 1, linetype = "BART-200"), colour = GREY) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = BLUE, alpha = 0.15) +
    geom_line(aes(colour = "Fixed-size SizeBART, E[f | M = k]"), linewidth = 0.7) + geom_point(aes(colour = "Fixed-size SizeBART, E[f | M = k]"), size = 1.6) +
    geom_pointrange(data = tsS[tsS$signal == s, ], aes(k, med, ymin = lo, ymax = hi, colour = "SizeBART, single chain"), size = 0.4, shape = 18) +
    scale_x_log10(limits = xl) + coord_cartesian(ylim = c(0.6, 1.6)) +
    scale_colour_manual(NULL, values = c("Fixed-size SizeBART, E[f | M = k]" = BLUE, "SizeBART, single chain" = ORANGE)) +
    scale_linetype_manual(NULL, values = c("BART-200" = "dashed")) +
    labs(title = sig_lab[[s]], x = NULL, y = "RMSE / BART-200") + th + theme(axis.text.x = element_blank())
  bot <- ggplot(pm[pm$signal == s, ], aes(k, p)) + geom_col(fill = BLUE, width = 0.03) + scale_x_log10(limits = xl) +
    labs(x = "Number of trees k (log scale)", y = "Posterior of M") + th
  top / bot + plot_layout(heights = c(2, 1))
}
sigs <- intersect(names(sig_lab), unique(rk$signal))
gB <- wrap_plots(lapply(sigs, panelB), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
savefig(gB, "fig_size_flatness.png", 2.9 * length(sigs), 3.8)

# C: one data set per signal (replication 1): count traces at 1x (burn-in included) and running RMSE of the chains
pick <- lapply(sigs, function(s) R[[which(vapply(R, function(z) z$signal == s && z$replication == min(vapply(R[vapply(R, `[[`, "", "signal") == s], `[[`, 0L, "replication")), TRUE))[1]]])
tr <- do.call(rbind, lapply(pick, function(z) do.call(rbind, lapply(seq_along(z$traces$x1), function(k)
  data.frame(signal = sig_lab[[z$signal]], chain = paste(PROTOCOL$chains[[k]]$init, PROTOCOL$chains[[k]]$M.init), sweep = seq_along(z$traces$x1[[k]]), M = z$traces$x1[[k]])))))
ru <- do.call(rbind, lapply(pick, function(z) cbind(signal = sig_lab[[z$signal]], z$lengths$x1$running, bart = mean(z$bart$seeds$rmse))))
ru$chain <- vapply(ru$chain, function(k) paste(PROTOCOL$chains[[k]]$init, PROTOCOL$chains[[k]]$M.init), "")
cols4 <- c(BLUE, ORANGE, AQUA, "#6250d6"); names(cols4) <- vapply(PROTOCOL$chains, function(s) paste(s$init, s$M.init), "")
tr$signal <- factor(tr$signal, sig_lab[sigs]); ru$signal <- factor(ru$signal, sig_lab[sigs])
burn <- PROTOCOL$lengths$x1$n.burn
gC1 <- ggplot(tr, aes(sweep, M, colour = chain)) + geom_vline(xintercept = c(burn / 2, burn), colour = GREY, linetype = "dotted") +
  geom_line(linewidth = 0.3) + facet_wrap(~signal, nrow = 1, scales = "free_y") + scale_colour_manual("Start", values = cols4) +
  labs(x = "Sweep (dotted: end of count warm-up, end of burn-in)", y = "Number of trees") + th
gC2 <- ggplot(ru, aes(s, rmse / bart, colour = chain)) + geom_hline(yintercept = 1, colour = GREY, linetype = "dashed") +
  geom_line(linewidth = 0.6) + geom_point(size = 1) + facet_wrap(~signal, nrow = 1) + scale_colour_manual("Start", values = cols4) +
  labs(x = "Stored draws used (after burn-in)", y = "RMSE of running mean / BART-200") + th
savefig(gC1 / gC2 + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "fig_traces.png", 8, 5.2)
cat("figures written to", res_dir, "\n")
