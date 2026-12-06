#!/usr/bin/env Rscript
# =============================================================================
# 04_app_figure.R -- Figure for Section 5: per CV repetition,
# (a) test RMSE of SizeBART, BART-50 and linear regression relative to BART-200 on the same folds (linear regression
# only when it is on the scale of the ensembles, otherwise its mean is given in the subtitle), (b) seconds per fit.
# Aggregates only (one value per method and repetition); no patient-level data. Run from the folder whose config.R
# defines the application (application/, or a subfolder such as application/calhousing/: Rscript ../04_app_figure.R).
# Usage: SIZEBART_APP_DATA=real Rscript 04_app_figure.R      Writes <results_dir>/tables/fig_application.png
# =============================================================================
source("config.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
set.seed(1L)  # fixed jitter, so that the figure is reproducible
cvr <- read_result(file.path(results_dir, "cv_results.rds"))
w_mean <- function(x, w) sum(x * w) / sum(w)
R <- do.call(rbind, lapply(split(cvr, list(cvr$method, cvr$rep), drop = TRUE), function(z)
  data.frame(method = z$method[1], rep = z$rep[1], rmse = sqrt(w_mean(z$rmse^2, z$n_test)), seconds = mean(z$seconds), M = mean(z$M_eff))))
ref <- R[R$method == "BART-200", ]; R$rel <- R$rmse / ref$rmse[match(R$rep, ref$rep)]
COL <- c("SizeBART" = "#0072B2", "BART-50" = "#E69F00", "BART-200" = "#D55E00", "Linear" = "#009E73")
SHP <- c("SizeBART" = 16, "BART-50" = 17, "BART-200" = 15, "Linear" = 18)
COL <- COL[names(COL) %in% R$method]; SHP <- SHP[names(COL)]
R$method <- factor(R$method, names(COL))
XA <- c("SizeBART" = "SizeBART", "BART-50" = "BART-50", "BART-200" = "BART-200", "Linear" = "Linear\nregression")
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "none")
# Linear regression is shown in panel (a) only when it is on the scale of the tree ensembles (mean relative RMSE
# below 1.15); otherwise its mean is stated in the panel subtitle, so that the comparison of the ensembles stays legible.
lin_rel <- mean(R$rel[R$method == "Linear"]); lin_off <- length(lin_rel) && !is.nan(lin_rel) && lin_rel > 1.15
RA <- R[R$method != "BART-200" & !(lin_off & R$method == "Linear"), ]; RA$method <- droplevels(RA$method)
sub_a <- if (lin_off) sprintf("Linear regression (not shown): %.2f on average", lin_rel) else NULL
pa <- ggplot(RA, aes(method, rel, colour = method, shape = method)) + geom_hline(yintercept = 1, colour = "grey40") +
  geom_jitter(width = 0.12, height = 0, size = 1.6) + scale_x_discrete(labels = XA) + scale_colour_manual(values = COL) +
  scale_shape_manual(values = SHP) + labs(x = NULL, y = "Test RMSE relative to BART-200", title = sprintf("(a) Accuracy, %d repetitions of 5-fold CV", cv$repeats),
                                  subtitle = sub_a) + th
# number of trees in the axis labels (no in-panel text): average posterior mean count for SizeBART, fixed size for BART
XL <- c("SizeBART" = sprintf("SizeBART\n(%.1f trees)", mean(R$M[R$method == "SizeBART"])), "BART-50" = "BART-50\n(50 trees)",
        "BART-200" = "BART-200\n(200 trees)", "Linear" = "Linear\nregression")
pb <- ggplot(R, aes(method, seconds, colour = method, shape = method)) + geom_jitter(width = 0.12, height = 0, size = 1.6) +
  scale_x_discrete(labels = XL) + scale_y_log10() + scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  labs(x = NULL, y = "Seconds per fit (log scale)", title = "(b) Computing time") + th
out <- file.path(results_dir, "tables", "fig_application.png"); dir.create(dirname(out), showWarnings = FALSE)
ggsave(out, pa | pb, width = 8, height = 3.2, dpi = 300, bg = "white", device = grDevices::png, type = "quartz"); cat("wrote", out, "\n")
