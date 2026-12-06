#!/usr/bin/env Rscript
# =============================================================================
# Main-text figure of Study 1 (prediction study): as the regression function becomes more complex, SizeBART uses
# more trees, while staying as accurate as or more accurate than BART-200 at a fraction of its time.
#   fig_adaptation.png   box plots over the 200 replications. Columns: (a) posterior mean number of trees of SizeBART
#                        (BART-50 and BART-200 as lines), (b) test RMSE relative to BART-200, (c) computing time
#                        relative to BART-200; rows: n = 1,500 and n = 5,000. Functions ordered from simplest to most
#                        complex. Settings: Friedman with sigma = 2, the other three functions with SNR 10.
# The full set of 18 settings stays in fig_prediction.png (paper/make_figures.R), now in the supplement.
# Reads output/summaries/prediction.rds (run paper/aggregate.R first); no simulation is rerun.
#   Rscript paper/make_fig_adaptation.R          (from simulations/; writes figures/)
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("R/common.R"); source("protocol.R")
root <- out_root(); fdir <- if (is_quick()) file.path(root, "figures") else "figures"
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

pr <- readRDS(file.path(root, "summaries", "prediction.rds"))
st <- pr[pr$arm == "standard" & ((pr$signal == "friedman" & pr$sigma == 2) | (pr$signal != "friedman" & pr$snr %in% 10)), ]
ref <- st[st$method == "BART_200", c("cell", "r", "rmse", "wall")]; names(ref)[3:4] <- c("rmse_ref", "wall_ref")
P <- merge(st[st$method %in% c("TS", "BART_50"), ], ref, by = c("cell", "r"))
stopifnot(all(table(P$cell, P$method) == 200L))

# Simplest to most complex, as measured by the trees SizeBART uses (the same order at both sample sizes).
fun_lab <- c(piecewise = "Piecewise", localized = "Localized", additive = "Additive", friedman = "Friedman")
meth_lab <- c(TS = "SizeBART", BART_50 = "BART-50")
# One row per replication, method and metric.
R <- rbind(data.frame(P[, c("signal", "n", "r", "method")], metric = "trees", v = P$M),
           data.frame(P[, c("signal", "n", "r", "method")], metric = "rmse", v = 100 * (P$rmse / P$rmse_ref - 1)),
           data.frame(P[, c("signal", "n", "r", "method")], metric = "time", v = 100 * P$wall / P$wall_ref))
R <- R[!(R$metric == "trees" & R$method == "BART_50"), ]        # BART-50 has 50 trees by construction (drawn as a line)
ord <- with(R[R$metric == "trees", ], tapply(v, signal, mean))
stopifnot(identical(names(sort(ord)), names(fun_lab)))
R$fun <- factor(fun_lab[R$signal], fun_lab)
R$method <- factor(meth_lab[R$method], meth_lab)
R$nlab <- factor(sprintf("n = %s", format(R$n, big.mark = ",")), sprintf("n = %s", format(sort(unique(R$n)), big.mark = ",")))
# Summaries quoted in the text: mean (and its Monte Carlo SE) and quartiles over replications.
A <- do.call(rbind, lapply(split(R, list(R$metric, R$n, R$fun, R$method), drop = TRUE), function(z)
  data.frame(metric = z$metric[1], n = z$n[1], fun = z$fun[1], method = z$method[1], mean = mean(z$v),
             se = stats::sd(z$v) / sqrt(nrow(z)), q25 = unname(quantile(z$v, 0.25)), median = stats::median(z$v),
             q75 = unname(quantile(z$v, 0.75)), reps = nrow(z))))
A <- A[order(A$metric, A$n, A$fun, A$method), ]
write.csv(A, file.path("tables", "fig_adaptation_values.csv"), row.names = FALSE)

COL  <- c("SizeBART" = "#0072B2", "BART-50" = "#E69F00")   # as in the other figures (Okabe-Ito): outline, whiskers, median
TINT <- c("SizeBART" = "#BFDCEF", "BART-50" = "#F8DFA8")   # light fills of the same hues, so short boxes still show their colour
REF <- "grey35"
th <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.title = element_blank(),
        strip.background = element_rect(fill = "grey95"), plot.title = element_text(size = 9.5),
        axis.text.x = element_text(size = 6.8, colour = "grey15"))
dodge <- position_dodge(width = 0.75)
# Whisker range (1.5 IQR rule) over all boxes of a metric; outlying replications are not drawn.
whisk <- function(metric) { D <- R[R$metric == metric, ]
  range(unlist(lapply(split(D$v, list(D$fun, D$n, D$method), drop = TRUE), function(v) grDevices::boxplot.stats(v)$stats[c(1, 5)]))) }
box <- function(D, width) geom_boxplot(aes(fill = method, colour = method), position = dodge, width = width, outlier.shape = NA,
                                       linewidth = 0.45, fatten = 1.6)
refline <- function(y, lab) list(geom_hline(yintercept = y, colour = REF, linetype = "dashed", linewidth = 0.4),
                                 if (nzchar(trimws(lab))) annotate("text", x = 0.64, y = y, label = lab, hjust = 0, vjust = -0.45, size = 2.4, colour = REF))
panel <- function(metric, title, ylab, refs, ylim, strip = FALSE) {
  D <- R[R$metric == metric, ]
  g <- ggplot(D, aes(fun, v)) + scale_x_discrete() + lapply(seq_along(refs), function(i) refline(refs[[i]], names(refs)[i])) +
    box(D, if (metric == "trees") 0.3 else 0.6) + facet_grid(nlab ~ .) +
    scale_fill_manual(values = TINT, drop = FALSE) + scale_colour_manual(values = COL, drop = FALSE) + coord_cartesian(ylim = ylim, xlim = c(0.6, 4.4), expand = FALSE) +
    labs(title = title, x = NULL, y = ylab) + th
  if (!strip) g <- g + theme(strip.text.y = element_blank())
  g
}
pad <- function(r, lo = 0.06, hi = 0.06) r + c(-1, 1) * diff(r) * c(lo, hi)
pa <- panel("trees", "(a) Number of trees", "Trees (SizeBART: posterior mean)", c("BART-200" = 200, "BART-50" = 50), c(0, 218)) +
  guides(fill = "none", colour = "none")   # one box per function (SizeBART); the legend comes from (b) and (c)
pb <- panel("rmse", "(b) Test RMSE", "% difference from BART-200 (lower is better)", c(" " = 0), pad(range(c(0, whisk("rmse"))), hi = 0.12))
pc <- panel("time", "(c) Computing time", "% of BART-200 time", c(" " = 100), c(0, 109), strip = TRUE)
p <- (pa | pb | pc) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        legend.key.size = unit(9, "pt"))
ggsave(file.path(fdir, "fig_adaptation.png"), p, width = 8, height = 4.2, dpi = 300, bg = "white", device = grDevices::png, type = "quartz")
cat("wrote", file.path(fdir, "fig_adaptation.png"), "\n")
print(A[, c("metric", "n", "fun", "method", "mean", "se", "q25", "median", "q75")], digits = 3, row.names = FALSE)
