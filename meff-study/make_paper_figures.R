#!/usr/bin/env Rscript
# =============================================================================
# Manuscript figures of the count-mixing study (Study 4). From meff-study/:   Rscript make_paper_figures.R
# Writes to figures/:
#   fig_count_flatness.png   main text: RMSE of E[f | M = k] (3 seeds averaged) relative to BART-200, single SizeBART
#                            chains, and the reference count posterior, per signal
#   fig_count_traces.png     appendix: data set 1 of each signal, count traces from 4 dispersed starts and running RMSE
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd() })()
setwd(here)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
sys.source("protocol.R", envir = globalenv())
R <- lapply(sort(Sys.glob(file.path(Sys.getenv("MEFF_OUT_ROOT", "output"), "*", "r*.rds"))), readRDS)
dir.create("figures", showWarnings = FALSE); fig_dir <- normalizePath("figures")
sig_lab <- c(friedman = "Friedman", piecewise = "Piecewise", additive = "Additive"); sigs <- names(sig_lab)
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; AQUA <- "#1baf7a"; VIOLET <- "#6250d6"; GREY <- "#8a8984"
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
savefig <- function(g, f, w, h) ggsave(file.path(fig_dir, f), g, width = w, height = h, dpi = 300, bg = "white", device = grDevices::png)
start_lab <- vapply(PROTOCOL$chains, function(s) if (s$init == "stumps") sprintf("%d stump%s", s$M.init, if (s$M.init > 1) "s" else "") else sprintf("%d prior trees", s$M.init), "")

# ---- main figure: flatness of E[f | M = k] where the count posterior sits ----
rk <- do.call(rbind, lapply(R, function(z) data.frame(signal = z$signal, k = z$fixed$rmse_avg$k,
                                                        rel = z$fixed$rmse_avg$rmse_avg / mean(z$bart$seeds$rmse))))
rkS <- do.call(rbind, lapply(split(rk, list(rk$signal, rk$k), drop = TRUE), function(x)
  data.frame(signal = x$signal[1], k = x$k[1], med = stats::median(x$rel), lo = stats::quantile(x$rel, 0.25), hi = stats::quantile(x$rel, 0.75))))
ts <- do.call(rbind, lapply(R, function(z) data.frame(signal = z$signal, Mbar = z$lengths$x20$count[["mean"]],
                                                        rel = z$lengths$x1$chains$rmse / mean(z$bart$seeds$rmse))))
tsS <- do.call(rbind, lapply(split(ts, ts$signal), function(x) data.frame(signal = x$signal[1], k = stats::median(x$Mbar),
  med = stats::median(x$rel), lo = stats::quantile(x$rel, 0.25), hi = stats::quantile(x$rel, 0.75))))
pm <- do.call(rbind, lapply(sigs, function(s) { L <- R[vapply(R, `[[`, "", "signal") == s]
  len <- max(vapply(L, function(z) length(z$lengths$x20$pmf), 0L))
  p <- rowMeans(vapply(L, function(z) c(z$lengths$x20$pmf, rep(0, len - length(z$lengths$x20$pmf))), numeric(len)))
  data.frame(signal = s, k = seq_len(len) - 1L, p = p) }))
pm <- pm[pm$k >= 1 & pm$p > 1e-4, ]
xl <- c(0.8, 230); L1 <- "Fixed size k: E[f | M = k]"; L2 <- "SizeBART, one chain"
panel <- function(s, first) {
  top <- ggplot(rkS[rkS$signal == s, ], aes(k, med)) +
    geom_hline(aes(yintercept = 1, linetype = "BART-200"), colour = GREY) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = BLUE, alpha = 0.15) +
    geom_line(aes(colour = L1), linewidth = 0.7) + geom_point(aes(colour = L1), size = 1.5) +
    geom_pointrange(data = tsS[tsS$signal == s, ], aes(k, med, ymin = lo, ymax = hi, colour = L2), size = 0.85, linewidth = 0.8, shape = 18) +
    scale_x_log10(limits = xl) + coord_cartesian(ylim = c(0.5, 1.6)) +
    scale_colour_manual(NULL, values = setNames(c(BLUE, ORANGE), c(L1, L2))) + scale_linetype_manual(NULL, values = c("BART-200" = "dashed")) +
    labs(title = sig_lab[[s]], x = NULL, y = if (first) "RMSE relative to BART-200" else NULL) + th + theme(axis.text.x = element_blank())
  bot <- ggplot(pm[pm$signal == s, ], aes(k, p)) + geom_col(fill = BLUE, width = 0.03) + scale_x_log10(limits = xl) +
    labs(x = "Number of trees (log scale)", y = if (first) "Count posterior" else NULL) + th
  top / bot + plot_layout(heights = c(2.2, 1))
}
g <- wrap_plots(Map(panel, sigs, c(TRUE, FALSE, FALSE)), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
savefig(g, "fig_count_flatness.png", 7.5, 3.8)

# ---- appendix: count traces and running RMSE, data set 1 of each signal ----
pick <- lapply(sigs, function(s) R[[which(vapply(R, function(z) z$signal == s && z$replication == 1L, TRUE))]])
tr <- do.call(rbind, lapply(pick, function(z) do.call(rbind, lapply(seq_along(z$traces$x1), function(k)
  data.frame(signal = sig_lab[[z$signal]], start = start_lab[k], sweep = seq_along(z$traces$x1[[k]]), M = z$traces$x1[[k]])))))
ru <- do.call(rbind, lapply(pick, function(z) { x <- z$lengths$x1$running; data.frame(signal = sig_lab[[z$signal]], start = start_lab[x$chain], s = x$s,
  rel = x$rmse / z$lengths$x20$pooled[["rmse"]]) }))
tr$signal <- factor(tr$signal, sig_lab); ru$signal <- factor(ru$signal, sig_lab); tr$start <- factor(tr$start, start_lab); ru$start <- factor(ru$start, start_lab)
cols4 <- setNames(c(BLUE, ORANGE, AQUA, VIOLET), start_lab); burn <- PROTOCOL$lengths$x1$n.burn
gC1 <- ggplot(tr, aes(sweep, M, colour = start)) + geom_vline(xintercept = c(burn / 2, burn), colour = GREY, linetype = "dotted") +
  geom_line(linewidth = 0.25) + facet_wrap(~signal, nrow = 1, scales = "free_y") + scale_colour_manual("Start", values = cols4) +
  labs(x = "Sweep", y = "Number of active trees") + th
gC2 <- ggplot(ru, aes(s, rel, colour = start)) + geom_hline(yintercept = 1, colour = GREY, linetype = "dashed") +
  geom_line(linewidth = 0.6) + geom_point(size = 1) + facet_wrap(~signal, nrow = 1) + scale_colour_manual("Start", values = cols4) +
  labs(x = "Retained draws used", y = "RMSE relative to reference") + th
savefig((gC1 + theme(legend.position = "none")) / gC2, "fig_count_traces.png", 7.5, 5)
cat("written:", file.path(fig_dir, c("fig_count_flatness.png", "fig_count_traces.png")), sep = "\n")
