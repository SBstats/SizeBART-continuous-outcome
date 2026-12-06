#!/usr/bin/env Rscript
# =============================================================================
# 03_app_cv_table.R -- body of Table Tab:AppCV (Section 5) and the numbers quoted in the text, from
# <results_dir>/cv_results.rds (02_cv_compare.R). Run from the folder whose config.R defines the application
# (application/, or a subfolder such as application/calhousing/: Rscript ../03_app_cv_table.R). Per repetition, fold metrics are weighted by fold size
# (RMSE through the pooled squared error); the table reports means over repetitions. SizeBART: the SizeBART 0.0.0
# default model and sampler. Trees: fixed size for BART, average posterior mean count over the CV fits for SizeBART,
# none for linear regression.
# RMSE, CRPS and coverage are printed with two decimals.
# Usage: SIZEBART_APP_DATA=real Rscript 03_app_cv_table.R [cv_results.rds]
# Writes <results_dir>/tables/app_cv_main.tex and app_cv_numbers.txt.
# =============================================================================
source("config.R")
f <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else file.path(results_dir, "cv_results.rds")
cvr <- read_result(f); tab_dir <- file.path(results_dir, "tables"); dir.create(tab_dir, showWarnings = FALSE)
w_mean <- function(x, w) sum(x * w) / sum(w)
R <- do.call(rbind, lapply(split(cvr, list(cvr$outcome, cvr$method, cvr$rep), drop = TRUE), function(z)
  data.frame(outcome = z$outcome[1], method = z$method[1], rep = z$rep[1], n = sum(z$n_test),
             rmse = sqrt(w_mean(z$rmse^2, z$n_test)), crps = w_mean(z$crps, z$n_test), cover95 = w_mean(z$cover95, z$n_test),
             width95 = w_mean(z$width95, z$n_test), seconds = mean(z$seconds), M_eff = mean(z$M_eff))))
ref <- R[R$method == "BART-200", ]; mr <- match(paste(R$outcome, R$rep), paste(ref$outcome, ref$rep))
R$d_rmse <- 100 * (R$rmse / ref$rmse[mr] - 1); R$d_crps <- 100 * (R$crps / ref$crps[mr] - 1); R$t_ratio <- R$seconds / ref$seconds[mr]
lab <- c("SizeBART" = "SizeBART", "BART-200" = "BART-200", "BART-50" = "BART-50", "Linear" = "Linear regression")
trees <- function(m, z) if (grepl("^BART", m)) sub("BART-", "", m) else if (m == "Linear") "--" else sprintf("%.1f", mean(z$M_eff))
f3 <- function(x) sprintf("%.3f", x); f2 <- function(x) sprintf("%.2f", x)
num <- file.path(tab_dir, "app_cv_numbers.txt"); cat("", file = num)
say <- function(...) { cat(sprintf(...), "\n", file = num, append = TRUE, sep = ""); cat(sprintf(...), "\n", sep = "") }
rows <- character(0)
for (o in unique(R$outcome)) {
  rows <- c(rows, sprintf("\\multicolumn{7}{l}{%s ($n=%d$)} \\\\", o, R$n[R$outcome == o][1]))
  for (m in names(lab)) { z <- R[R$outcome == o & R$method == m, ]; if (!nrow(z)) next
    rows <- c(rows, sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", lab[[m]], f2(mean(z$rmse)), f2(mean(z$crps)), f2(mean(z$cover95)),
                            f2(mean(z$width95)), f2(mean(z$seconds)), trees(m, z)))
    if (m != "BART-200") say("[%s] %s vs BART-200: dRMSE %+.2f%% (SE %.2f, range %+.2f..%+.2f), dCRPS %+.2f%% (SE %.2f), time ratio %.3f (range %.3f-%.3f)",
                             o, lab[[m]], mean(z$d_rmse), sd(z$d_rmse) / sqrt(nrow(z)), min(z$d_rmse), max(z$d_rmse), mean(z$d_crps),
                             sd(z$d_crps) / sqrt(nrow(z)), mean(z$t_ratio), min(z$t_ratio), max(z$t_ratio))
    say("[%s] %s: RMSE %.4f, CRPS %.4f, cover %.4f, width %.3f, sec %.3f%s", o, lab[[m]], mean(z$rmse), mean(z$crps),
        mean(z$cover95), mean(z$width95), mean(z$seconds),
        if (m == "Linear") "" else sprintf(", M_eff %.2f (fold range %.1f-%.1f)", mean(z$M_eff),
                                           min(cvr$M_eff[cvr$outcome == o & cvr$method == m]), max(cvr$M_eff[cvr$outcome == o & cvr$method == m])))
  }
}
# Paired comparisons of SizeBART with every other method (per repetition), wins out of the repetitions, and the
# cross-validated R^2 = 1 - MSE_CV / var(y) of each method (var(y) over the analysis sample).
for (o in unique(R$outcome)) {
  vy <- stats::var(load_analysis_data()[[outcomes[[o]]]], na.rm = TRUE)
  ts <- R[R$outcome == o & R$method == "SizeBART", ]
  for (m in setdiff(names(lab), "SizeBART")) { z <- R[R$outcome == o & R$method == m, ]; if (!nrow(z) || !nrow(ts)) next
    z <- z[match(ts$rep, z$rep), ]; dr <- 100 * (ts$rmse / z$rmse - 1); dc <- 100 * (ts$crps / z$crps - 1)
    say("[%s] SizeBART vs %s (paired): dRMSE %+.2f%% (SE %.2f), lower RMSE in %d of %d repetitions; dCRPS %+.2f%% (SE %.2f); time ratio %.3f",
        o, lab[[m]], mean(dr), sd(dr) / sqrt(length(dr)), sum(dr < 0), length(dr), mean(dc), sd(dc) / sqrt(length(dc)), mean(ts$seconds / z$seconds)) }
  for (m in names(lab)) { z <- R[R$outcome == o & R$method == m, ]; if (!nrow(z)) next
    say("[%s] %s: cross-validated R^2 %.3f (var(y) %.4f, SD(y) %.4f)", o, lab[[m]], mean(1 - z$rmse^2 / vy), vy, sqrt(vy)) }
}
prov <- attr(cvr, "provenance"); for (k in grep("_lib$", names(prov), value = TRUE)) prov[[k]] <- basename(prov[[k]]); if (!is.null(prov)) say("provenance: %s", paste(names(prov), unlist(prov), sep = "=", collapse = "; "))
writeLines(rows, file.path(tab_dir, "app_cv_main.tex")); cat(rows, sep = "\n")
