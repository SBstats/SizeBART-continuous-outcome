#!/usr/bin/env Rscript
# Study 1: test log predictive density table (Appendix D, Tab:PredLPD).
# From simulations/:   Rscript paper/make_tab_prediction_lpd.R
# Reads output/summaries/prediction.rds (standard arm) and writes tables/tab_prediction_lpd.tex,
# in the same layout as tables/tab_prediction_rmse.tex. Prints the count of settings in which
# SizeBART is highest or within 0.005 of the highest (all six methods), as quoted in Section 4.2.
x <- readRDS("output/summaries/prediction.rds"); x <- x[x$arm == "standard", ]
ms <- c("TS", "Fix_50", "Fix_200", "BART_50", "BART_200", "CV_Fix")
cells <- unique(x[, c("cell", "signal", "n", "sigma", "snr")])
cells <- cells[order(match(cells$signal, c("friedman", "piecewise", "additive", "localized")), cells$n,
                     ifelse(cells$signal == "friedman", cells$sigma, cells$snr)), ]
lab <- c(friedman = "Friedman", piecewise = "Piecewise", additive = "Additive", localized = "Localized")
rows <- character(0); within <- 0L
for (i in seq_len(nrow(cells))) {
  d <- x[x$cell == cells$cell[i], ]
  m <- sapply(ms, function(k) mean(d$lpd[d$method == k]))
  s <- sapply(ms, function(k) { v <- d$lpd[d$method == k]; sd(v) / sqrt(length(v)) })
  within <- within + (max(m) - m[["TS"]] <= 0.005)
  noise <- if (cells$signal[i] == "friedman") sprintf("$\\sigma=%g$", cells$sigma[i]) else sprintf("SNR %g", cells$snr[i])
  rows <- c(rows, paste0(lab[[cells$signal[i]]], " & ", cells$n[i], " & ", noise, " & ",
                         paste(sprintf("$%.3f$ (%.3f)", m, s), collapse = " & "), " \\\\"))
}
out <- c("\\begin{table}[htbp]", "\\centering",
  "\\caption{Test log predictive density for new responses (Appendix~\\ref{Appendix::D::Protocol}), mean (Monte Carlo SE) over 200 replications (CV fixed size: first 50). Higher is better.}",
  "\\label{Tab:PredLPD}", "\\small", "\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{lllcccccc}", "\\toprule",
  "Signal & $n$ & Noise & SizeBART & Fix-50 & Fix-200 & BART-50 & BART-200 & CV fixed \\\\", "\\midrule",
  rows, "\\bottomrule", "\\end{tabular}", "}", "\\end{table}")
writeLines(out, "tables/tab_prediction_lpd.tex")
cat("SizeBART highest or within 0.005:", within, "of", nrow(cells), "settings\n")
