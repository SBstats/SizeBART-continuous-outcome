#!/usr/bin/env Rscript
# =============================================================================
# Manuscript figures from output/summaries/ (run paper/aggregate.R first). One message per figure; secondary
# statistics go to the tables (paper/make_tables.R).
#   fig_motivating.png     a fixed size can be too small or too large; SizeBART learns a size close to the best one
#   fig_prediction.png     SizeBART does not lose accuracy and is faster: (a) test RMSE and (b) computing time,
#                          both relative to BART-200, in every setting of the prediction study
#   fig_scaling.png        the saving persists as n grows (scaling study)
# Colours: one fixed colour per method in every figure (colour-blind safe, Okabe-Ito), with shapes as a second cue.
#   Rscript paper/make_figures.R          (writes figures/; quick mode: tmp/quicktest_output/figures/)
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("R/common.R"); source("protocol.R")
root <- out_root(); S <- function(x) { f <- file.path(root, "summaries", paste0(x, ".rds")); if (file.exists(f)) readRDS(f) else NULL }
fdir <- if (is_quick()) file.path(root, "figures") else "figures"; dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
LAB <- c(TS = "SizeBART", BART_50 = "BART-50", BART_200 = "BART-200", Fix_50 = "Fixed-size SizeBART, 50", Fix_200 = "Fixed-size SizeBART, 200",
         CV_Fix = "CV fixed size")
COL <- c("SizeBART" = "#0072B2", "BART-50" = "#E69F00", "BART-200" = "#D55E00", "Fixed-size SizeBART, 200" = "#009E73",
         "Fixed-size SizeBART, 50" = "#56B4E9", "CV fixed size" = "#CC79A7")
SHP <- c("SizeBART" = 16, "BART-50" = 17, "BART-200" = 15, "Fixed-size SizeBART, 200" = 4, "Fixed-size SizeBART, 50" = 1, "CV fixed size" = 23)   # solid markers for every plotted method (23: filled diamond, same size as 16/17)
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.background = element_rect(fill = "grey95"),
                                       legend.title = element_blank())
save <- function(p, name, w, h) { ggsave(file.path(fdir, name), p, width = w, height = h, dpi = 300, bg = "white", device = grDevices::png, type = "quartz"); cat("wrote", file.path(fdir, name), "\n") }
mse <- function(v) c(m = mean(v), se = stats::sd(v) / sqrt(length(v)))
sig_lab <- function(signal) c(friedman = "Friedman", piecewise = "Piecewise", additive = "Additive", localized = "Localized")[signal]
setting_lab <- function(d) {
  l <- ifelse(d$signal == "friedman", sprintf("n = %gk, \u03c3 = %g", d$n / 1000, d$sigma), sprintf("n = %gk, SNR %g", d$n / 1000, d$snr))
  o <- order(d$n, ifelse(d$signal == "friedman", d$sigma, d$snr)); factor(l, unique(l[o]))
}

# ---- motivating ----
mo <- S("motivating")
if (!is.null(mo)) {
  r <- mo$rows; r$fam <- ifelse(r$method == "TS", "SizeBART", "BART")
  A <- do.call(rbind, lapply(split(r, list(r$n, r$method), drop = TRUE), function(z)
    data.frame(n = z$n[1], method = z$method[1], fam = z$fam[1], M = mean(z$M), rmse = mean(z$rmse), se = stats::sd(z$rmse) / sqrt(nrow(z)))))
  A$nlab <- factor(sprintf("n = %d", A$n), sprintf("n = %d", sort(unique(A$n))))
  B <- A[A$fam == "BART", ]; T <- A[A$fam == "SizeBART", ]
  p <- ggplot(B, aes(M, rmse)) + geom_line(colour = COL[["BART-200"]]) +
    geom_pointrange(aes(ymin = rmse - 2 * se, ymax = rmse + 2 * se), colour = COL[["BART-200"]], shape = SHP[["BART-200"]], size = 0.3) +
    geom_hline(data = T, aes(yintercept = rmse), colour = COL[["SizeBART"]], linetype = "dashed") +
    geom_point(data = T, colour = COL[["SizeBART"]], shape = SHP[["SizeBART"]], size = 2.5) +
    geom_vline(xintercept = 10, colour = "grey50", linetype = "dotted") +
    annotate("text", x = 10.8, y = Inf, label = "10 generating trees", hjust = 0, vjust = 1.6, size = 2.8, colour = "grey35") +
    geom_text(data = T, aes(label = sprintf("SizeBART (%.0f trees)", M)), colour = COL[["SizeBART"]], hjust = -0.12, vjust = -0.9, size = 3) +
    scale_x_log10(breaks = PROTOCOL$motivating$bart_M, expand = expansion(mult = c(0.04, 0.04))) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) + facet_wrap(~nlab, scales = "free_y") +
    labs(x = "Number of trees (BART: fixed; SizeBART: posterior mean)", y = "Test RMSE") + th
  save(p, "fig_motivating.png", 7, 3)
}

# ---- prediction: accuracy and time relative to BART-200; scaling ----
pr <- S("prediction")
if (!is.null(pr)) {
  st <- pr[pr$arm == "standard", ]
  st$sig <- factor(sig_lab(st$signal), c("Friedman", "Piecewise", "Additive", "Localized")); st$lab <- setting_lab(st)
  ref <- st[st$method == "BART_200", c("cell", "r", "rmse", "wall")]; names(ref)[3:4] <- c("rmse_ref", "wall_ref")
  P <- merge(st, ref, by = c("cell", "r"))
  rel <- function(var, refv, methods) do.call(rbind, lapply(split(P[P$method %in% methods, ], list(P$cell[P$method %in% methods], P$method[P$method %in% methods]), drop = TRUE),
    function(z) { v <- z[[var]] / z[[refv]]; data.frame(sig = z$sig[1], lab = z$lab[1], method = LAB[[z$method[1]]], m = mean(v), se = stats::sd(v) / sqrt(nrow(z))) }))
  dot <- function(D, ylab, logy = FALSE, ref = 1) {
    D$method <- factor(D$method, names(COL)[names(COL) %in% D$method])
    g <- ggplot(D, aes(lab, m, colour = method, shape = method, fill = method)) + geom_hline(yintercept = ref, colour = "grey40") +
      geom_pointrange(aes(ymin = m - 2 * se, ymax = m + 2 * se), position = position_dodge(width = 0.6), size = 0.35, fatten = 4, linewidth = 0.5) +
      facet_grid(. ~ sig, scales = "free_x", space = "free_x") + scale_colour_manual(values = COL) + scale_fill_manual(values = COL) + scale_shape_manual(values = SHP) +
      labs(x = NULL, y = ylab) + th + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    if (logy) g + scale_y_log10() else g
  }
  meth <- c("TS", "BART_50", "CV_Fix")
  pa <- dot(rel("rmse", "rmse_ref", meth), "Test RMSE relative to BART-200") + labs(title = "(a) Accuracy") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none")
  pb <- dot(rel("wall", "wall_ref", meth), "Time relative to BART-200 (log scale)", logy = TRUE) + labs(title = "(b) Computing time") +
    theme(strip.text = element_blank())
  save(pa / pb + plot_layout(heights = c(1, 1)), "fig_prediction.png", 8, 6.5)
}
sc <- S("scaling")
if (!is.null(sc)) {
  A <- do.call(rbind, lapply(split(sc, list(sc$signal, sc$n, sc$method), drop = TRUE), function(z)
    data.frame(sig = sig_lab(z$signal[1]), n = z$n[1], method = LAB[[z$method[1]]], wall = mean(z$wall), M = mean(z$M))))
  mx <- A[A$method == "SizeBART" & A$n == max(A$n), ]
  st <- setNames(sprintf("%s (SizeBART: %.0f trees at n = %gk)", mx$sig, mx$M, max(A$n) / 1000), mx$sig)
  A$sig <- factor(st[A$sig], st[c("Friedman", "Piecewise", "Additive")]); A$method <- factor(A$method, c("SizeBART", "BART-50", "BART-200"))
  p <- ggplot(A, aes(n, wall, colour = method, shape = method)) + geom_line() + geom_point(size = 2) +
    scale_x_log10(breaks = PROTOCOL$scaling$n, labels = function(x) paste0(x / 1000, "k")) + scale_y_log10() + facet_wrap(~sig) +
    scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) + labs(x = "Training sample size n", y = "Seconds per fit (log scale)") + th
  save(p, "fig_scaling.png", 8, 3.4)
}
