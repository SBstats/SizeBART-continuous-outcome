#!/usr/bin/env Rscript
# =============================================================================
# Infinite BART against the stored Study 1 fits of the same data sets (replications 1-50).
#   Rscript 08-infinite-bart/compare.R            (from simulations/, after output/infinite_bart/ is copied back)
# Writes
#   tables/infinite_bart_rows.csv       one row per fit (all metrics)
#   tables/infinite_bart_summary.csv    per setting and method: means, Monte Carlo SEs, paired comparisons
#   tables/tab_infinite_bart_trees.tex  posterior mean number of trees across data sets: median (10th, 90th percentiles),
#                                       SizeBART and the two infinite BART configurations
#   tables/infinite_bart_timing.csv     the local timing study (timing_fit.R / run_timing.sh), one fit per method and setting
#   figures/fig_infinite_bart.png       SizeBART and the two infinite BART configurations, by setting: (a) test RMSE over the
#                                       50 data sets fitted on the cluster, (b) elapsed time of one sampler run (1000 burn-in + 5000
#                                       iterations, no prediction) from the local timing study, both methods on one laptop
# Environment: IBART_OUT_ROOT reads another output root (pilot results; tables and figure then go under it).
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; dirname(normalizePath(sub("^--file=", "", f))) })()
setwd(file.path(here, ".."))
for (f in c("R/common.R", "protocol.R", "08-infinite-bart/protocol_08.R")) sys.source(f, envir = globalenv())
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
oroot <- Sys.getenv("IBART_OUT_ROOT", file.path("output", "infinite_bart"))
alt <- nzchar(Sys.getenv("IBART_OUT_ROOT"))
tdir <- if (alt) file.path(oroot, "tables") else "tables"; fdir <- if (alt) file.path(oroot, "figures") else "figures"
dir.create(tdir, showWarnings = FALSE); dir.create(fdir, showWarnings = FALSE)
gm <- function(x, v) if (v %in% names(x$metrics)) x$metrics[[v]] else NA_real_
nz <- function(v) if (is.null(v)) NA_real_ else v

# ---- one row per fit ----
row_of <- function(x) {
  ib <- !is.null(x$K_draws); K <- if (ib) x$K_draws else x$M_draws
  data.frame(cell = x$cell, r = x$replication, method = x$method, data_seed = x$data_seed,
    rmse = gm(x, "rmse"), lpd = gm(x, "lpd"), cover_f = gm(x, "cover_f"), width_f = gm(x, "width_f"),
    cover_y = gm(x, "cover_y"), width_y = gm(x, "width_y"), sigma_true = x$sigma, sigma_post = nz(x$sigma_post),
    ess_sigma2 = nz(x$ess_sigma2), wall = x$wall, wall_mcmc = nz(x$wall_mcmc), wall_pred = nz(x$wall_pred), M = x$M[["mean"]],
    tpo = if (ib) x$trees_per_obs[["Mean"]] else if (!is.null(K)) x$M[["mean"]] else NA_real_,
    K_range = if (!is.null(K)) diff(range(K)) else NA_real_,
    K_drift = if (!is.null(K)) { h <- length(K) %/% 2; mean(K[-seq_len(h)]) - mean(K[seq_len(h)]) } else NA_real_,
    stringsAsFactors = FALSE)
}
rows <- list()
for (cell in IBART$settings$cell) {
  for (f in list.files(file.path(oroot, cell), "^r[0-9]+_IBART_[a-z]+[.]rds$", full.names = TRUE)) {
    x <- readRDS(f)
    if (isTRUE(x$tag$pilot) && !alt) stop(f, ": pilot result in the production output", call. = FALSE)
    if (!identical(x$ibart_commit, IBART$commit)) stop(f, ": infinite BART code at another commit", call. = FALSE)
    rows[[length(rows) + 1]] <- row_of(x)
    if (x$method != IBART$configs[1]) next             # the Study 1 fits are added once per replication
    for (m in IBART$compare_methods) {
      g <- file.path("output", "prediction", cell, sprintf("r%03d_%s.rds", x$replication, m))
      if (!file.exists(g)) next
      y <- readRDS(g); rows[[length(rows) + 1]] <- row_of(y)
    }
  }
}
if (!length(rows)) stop("no infinite BART results under ", oroot, call. = FALSE)
D <- do.call(rbind, rows)
D$fit_time <- ifelse(is.na(D$wall_mcmc), D$wall, D$wall_mcmc)
chk <- tapply(D$data_seed, paste(D$cell, D$r), function(s) length(unique(s)) == 1)
if (!all(chk)) stop("data seeds differ between methods for: ", paste(names(chk)[!chk], collapse = ", "), call. = FALSE)
nfit <- table(D$cell, D$method); print(nfit)
ref <- D[D$method == "BART_200", c("cell", "r", "rmse", "wall")]; names(ref)[3:4] <- c("rmse_ref", "wall_ref")
D <- merge(D, ref, all.x = TRUE); D$rel <- D$rmse / D$rmse_ref; D$rel_wall <- D$wall / D$wall_ref
ts <- D[D$method == "TS", c("cell", "r", "rmse", "lpd", "wall")]; names(ts)[3:5] <- c("rmse_ts", "lpd_ts", "wall_ts")
D <- merge(D, ts, all.x = TRUE)

# ---- summary ----
se <- function(v) stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))
mn <- function(v) mean(v, na.rm = TRUE)
S <- do.call(rbind, lapply(split(D, list(D$cell, D$method), drop = TRUE), function(z) data.frame(
  cell = z$cell[1], method = z$method[1], reps = nrow(z), rmse = mn(z$rmse), rmse_se = se(z$rmse),
  rel = mn(z$rel), rel_se = se(z$rel), lpd = mn(z$lpd), lpd_se = se(z$lpd), wall = mn(z$wall), wall_mcmc = mn(z$wall_mcmc),
  wall_pred = mn(z$wall_pred), fit_time = mn(z$fit_time), fit_time_se = se(z$fit_time),
  fit_vs_ts = mn(z$fit_time / z$wall_ts), time_vs_ts = mn(z$wall / z$wall_ts), time_vs_b200 = mn(z$rel_wall), M = mn(z$M),
  tpo = mn(z$tpo), cover_f = mn(z$cover_f), width_f = mn(z$width_f), cover_y = mn(z$cover_y), width_y = mn(z$width_y),
  sigma_true = z$sigma_true[1], sigma_post = mn(z$sigma_post), ess_sigma2 = stats::median(z$ess_sigma2, na.rm = TRUE),
  K_range_med = stats::median(z$K_range, na.rm = TRUE), K_drift = mn(z$K_drift), share_K_range_le2 = mn(z$K_range <= 2),
  ts_lower_rmse = mn(z$rmse_ts < z$rmse), ts_higher_lpd = mn(z$lpd_ts > z$lpd))))
mord <- c("TS", IBART$configs, "BART_50", "BART_200", "CV_Fix")
S <- S[order(match(S$cell, IBART$settings$cell), match(S$method, mord)), ]
utils::write.csv(D, file.path(tdir, "infinite_bart_rows.csv"), row.names = FALSE)
utils::write.csv(S, file.path(tdir, "infinite_bart_summary.csv"), row.names = FALSE)
print(S[, c("cell", "method", "rmse", "rel", "rel_se", "lpd", "wall", "time_vs_ts", "M", "tpo", "cover_f", "width_f",
            "sigma_post", "K_range_med", "ts_lower_rmse")], digits = 3, row.names = FALSE)

# ---- LaTeX tables (rows: setting x method) ----
LAB <- c(TS = "SizeBART", IBART_paper = "Infinite BART, default", IBART_cal = "Infinite BART, calibrated", BART_50 = "BART-50",
         BART_200 = "BART-200", CV_Fix = "CV fixed size")
SL <- c(friedman_n1500_s1.0 = "Friedman, $n=1500$, $\\sigma=1$", friedman_n5000_s1.0 = "Friedman, $n=5000$, $\\sigma=1$",
        piecewise_n1500_snr10 = "Piecewise constant, $n=1500$, SNR 10", additive_n1500_snr10 = "Additive, $n=1500$, SNR 10")
fx <- function(x, d = 3) { v <- formatC(x, format = "f", digits = d); ifelse(is.na(x), "--", ifelse(x < 0, paste0("$", v, "$"), v)) }
bold_min <- function(v, d = 3, max = FALSE) { s <- fx(v, d); b <- if (max) which.max(round(v, d)) else which.min(round(v, d))
  w <- round(v, d) == round(v[b], d)
  s[w] <- ifelse(startsWith(s[w], "$"), sub("^\\$(.*)\\$$", "$\\\\mathbf{\\1}$", s[w]), paste0("\\textbf{", s[w], "}")); s }
tab <- function(body, ncol, head, cap, lab, file) {
  tex <- c("\\begin{table}[htbp]", "\\centering", sprintf("\\caption{%s}", cap), sprintf("\\label{%s}", lab), "\\small",
    sprintf("\\begin{tabular}{l%s}", strrep("c", ncol)), "\\toprule", head, "\\midrule", body, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(tex, file.path(tdir, file)); cat("wrote", file.path(tdir, file), "\n")
}
sec <- function(cl, ncol) sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", ncol + 1, SL[[cl]])
# ---- table: posterior mean number of trees across data sets, median (10th, 90th percentiles) ----
m3 <- c("TS", IBART$configs)
qf <- function(v) sprintf("%s (%s, %s)", fx(stats::median(v), 1), fx(stats::quantile(v, 0.1, names = FALSE), 1),
                          fx(stats::quantile(v, 0.9, names = FALSE), 1))
body3 <- vapply(IBART$settings$cell, function(cl) {
  v <- vapply(m3, function(m) qf(D$M[D$cell == cl & D$method == m]), "")
  sprintf("%s & %s \\\\", SL[[cl]], paste(v, collapse = " & ")) }, "")
tab(body3, 3, sprintf("Setting & %s \\\\", paste(LAB[m3], collapse = " & ")),
  sprintf(paste0("Posterior mean number of trees across the $%d$ data sets of each setting: median ($10$th, $90$th percentiles). ",
    "For SizeBART, the number is the number of active trees, and for infinite BART, the number of trees used by at least one observation."),
    IBART$reps), "Tab:InfiniteBARTTrees", "tab_infinite_bart_trees.tex")

# ---- figure: test RMSE of SizeBART and the two infinite BART configurations ----
FL <- c(TS = "SizeBART", IBART_paper = "Infinite BART, default", IBART_cal = "Infinite BART, calibrated")
COL <- c("SizeBART" = "#0072B2", "Infinite BART, default" = "#000000", "Infinite BART, calibrated" = "#999999")
SHP <- c("SizeBART" = 16, "Infinite BART, default" = 15, "Infinite BART, calibrated" = 18)
CL <- c(friedman_n1500_s1.0 = "Friedman\nn = 1500, σ = 1", friedman_n5000_s1.0 = "Friedman\nn = 5000, σ = 1",
        piecewise_n1500_snr10 = "Piecewise constant\nn = 1500, SNR 10", additive_n1500_snr10 = "Additive\nn = 1500, SNR 10")
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
  strip.background = element_rect(fill = "grey95"), legend.title = element_blank())
A <- S[S$method %in% names(FL), ]; A$m <- factor(FL[A$method], names(COL)); A$cl <- factor(CL[A$cell], CL)
pa <- ggplot(A, aes(m, rmse, colour = m, shape = m)) +
  geom_pointrange(aes(ymin = rmse - 2 * rmse_se, ymax = rmse + 2 * rmse_se), size = 0.6, linewidth = 0.6) +
  facet_wrap(~cl, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  labs(x = NULL, y = "Test RMSE", title = "(a) Test RMSE") + th +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_text(size = 8))
tf <- list.files(file.path("output", "infinite_bart_timing"), "[.]rds$", full.names = TRUE)
if (length(tf) != 3L * nrow(IBART$settings)) stop("local timing study incomplete: ", length(tf), " of 12 fits", call. = FALSE)
TT <- do.call(rbind, lapply(tf, function(f) { x <- readRDS(f)
  data.frame(cell = x$cell, method = x$method, elapsed = x$elapsed, cpu = x$cpu, trees = x$trees, package = x$package,
             machine = x$machine, data_seed = x$data_seed) }))
TT <- TT[order(match(TT$cell, IBART$settings$cell), match(TT$method, names(FL))), ]
utils::write.csv(TT, file.path(tdir, "infinite_bart_timing.csv"), row.names = FALSE); print(TT[, 1:5], digits = 4, row.names = FALSE)
TT$m <- factor(FL[TT$method], names(COL)); TT$cl <- factor(CL[TT$cell], CL)
pb <- ggplot(TT, aes(m, elapsed, colour = m, shape = m)) +   # one fit per setting (no error bars); pointrange keys match (a)
  geom_pointrange(aes(ymin = elapsed, ymax = elapsed), size = 0.6, linewidth = 0.6) +
  facet_wrap(~cl, nrow = 1, scales = "free_y") +
  scale_y_log10(limits = c(1, 5000), breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000")) +
  scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  labs(x = NULL, y = "Seconds per fit (log scale)", title = "(b) Computing time of one fit") + th +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_text(size = 8))
fig <- (pa / pb) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fdir, "fig_infinite_bart.png"), fig, width = 8, height = 6, dpi = 300, bg = "white",
       device = grDevices::png, type = "quartz")
cat("wrote", file.path(fdir, "fig_infinite_bart.png"), "\n")
