#!/usr/bin/env Rscript
# =============================================================================
# Manuscript and supplement tables (LaTeX, booktabs) from output/summaries/ (run paper/aggregate.R first).
# Means with Monte Carlo standard errors to 3 decimals (so that small SEs are not shown as 0.00).
#   tab_prediction_rmse.tex, tab_prediction_time.tex   (18 settings x methods)
#   tab_equal_time.tex      Friedman, RMSE relative to standard-length BART-200 at 1/4, 1/2, 1 x its time
#   tab_sensitivity.tex     inclusion prior, leaf scale, truncation bound
#   tab_scaling.tex         time, RMSE and count as n grows
#   tab_motivating.tex      RMSE, squared bias, variance and time by number of trees
#   tab_convergence.tex     four dispersed chains: Rhat and ESS of f(x) and of the count (Appendix C)
#   Rscript paper/make_tables.R      (writes tables/; quick mode: tmp/quicktest_output/tables/)
# =============================================================================
source("R/common.R"); source("protocol.R"); sys.source("07-convergence/protocol_07.R", envir = globalenv())
root <- out_root(); S <- function(x) { f <- file.path(root, "summaries", paste0(x, ".rds")); if (file.exists(f)) readRDS(f) else NULL }
tdir <- if (is_quick()) file.path(root, "tables") else "tables"; dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
f3 <- function(x) formatC(x, format = "f", digits = 3); f2 <- function(x) formatC(x, format = "f", digits = 2); f1 <- function(x) formatC(x, format = "f", digits = 1)
ms <- function(v, f = f3) sprintf("%s (%s)", f(mean(v)), f(stats::sd(v) / sqrt(length(v))))
LAB <- c(TS = "SizeBART", Fix_50 = "Fix-50", Fix_200 = "Fix-200", BART_50 = "BART-50", BART_200 = "BART-200", CV_Fix = "CV fixed")
SIG <- c(friedman = "Friedman", piecewise = "Piecewise", additive = "Additive", localized = "Localized")
write_tab <- function(name, header, body, align, caption, label) {
  x <- c("\\begin{table}[htbp]", "\\centering", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label), "\\small",
         if (nchar(gsub("[^clr]", "", align)) > 7) "\\resizebox{\\textwidth}{!}{%" else NULL,
         sprintf("\\begin{tabular}{%s}", align), "\\toprule", paste(header, collapse = " & ") |> paste("\\\\"), "\\midrule",
         vapply(seq_len(nrow(body)), function(i) paste(paste(body[i, ], collapse = " & "), "\\\\"), ""), "\\bottomrule", "\\end{tabular}",
         if (nchar(gsub("[^clr]", "", align)) > 7) "}" else NULL, "\\end{table}")
  writeLines(x, file.path(tdir, name)); cat("wrote", file.path(tdir, name), "\n")
}
set_lab <- function(signal, n, sigma, snr) ifelse(signal == "friedman", sprintf("%s & %d & $\\sigma=%g$", SIG[signal], n, sigma), sprintf("%s & %d & SNR %g", SIG[signal], n, snr))

pr <- S("prediction")
if (!is.null(pr)) {
  st <- pr[pr$arm == "standard", ]; cells <- unique(st[, c("cell", "signal", "n", "sigma", "snr")])
  cells <- cells[order(match(cells$signal, names(SIG)), cells$n, ifelse(cells$signal == "friedman", cells$sigma, cells$snr)), ]
  meth <- intersect(names(LAB), unique(st$method))
  tabby <- function(fun) t(vapply(seq_len(nrow(cells)), function(i) { z <- st[st$cell == cells$cell[i], ]
    c(set_lab(cells$signal[i], cells$n[i], cells$sigma[i], cells$snr[i]), vapply(meth, function(m) if (any(z$method == m)) fun(z[z$method == m, ]) else "--", "")) }, character(1 + length(meth))))
  hdr <- c("Signal & $n$ & Noise", LAB[meth]); al <- paste0("lll", strrep("c", length(meth)))
  write_tab("tab_prediction_rmse.tex", hdr, tabby(function(z) ms(z$rmse)), al,
            sprintf("Test RMSE, mean (Monte Carlo SE) over %d replications (CV fixed size: first %d).", PROTOCOL$prediction$reps, PROTOCOL$prediction$cv_reps), "Tab:PredRMSE")
  write_tab("tab_prediction_time.tex", hdr, tabby(function(z) sprintf("%s / %s", f2(mean(z$wall)), f1(mean(z$M)))), al,
            "Single-core seconds per fit (CV fixed size: all candidate fits and the refit) / average number of trees (SizeBART: posterior mean count; CV: selected size).", "Tab:PredTime")
  eq <- pr[pr$signal == "friedman" & pr$r <= PROTOCOL$prediction$equal_time$reps, ]
  ref <- eq[eq$arm == "standard" & eq$method == "BART_200", c("cell", "r", "rmse")]; names(ref)[3] <- "ref"
  eq <- merge(eq[eq$arm != "standard" & eq$method %in% PROTOCOL$prediction$equal_time$methods, ], ref)
  if (nrow(eq)) {
    fc <- cells[cells$signal == "friedman", ]
    body <- t(vapply(seq_len(nrow(fc)), function(i) c(sprintf("%d & %g", fc$n[i], fc$sigma[i]), unlist(lapply(c("short", "mid", "long"), function(b)
      vapply(PROTOCOL$prediction$equal_time$methods, function(m) { z <- eq[eq$cell == fc$cell[i] & eq$arm == paste0("eqtime_", b) & eq$method == m, ]
        if (nrow(z)) ms(z$rmse / z$ref) else "--" }, "")))), character(1 + 9)))
    write_tab("tab_equal_time.tex", c("$n$ & $\\sigma$", paste0(rep(c("1/4: ", "1/2: ", "1: "), each = 3), LAB[PROTOCOL$prediction$equal_time$methods])),
              body, paste0("ll", strrep("c", 9)), "Friedman settings at equal computing time: test RMSE relative to the standard-length BART-200 fit (mean, SE) at budgets of 1/4, 1/2 and 1 times the standard BART-200 time.", "Tab:EqualTime")
  }
}

se <- S("sensitivity")
if (!is.null(se)) {
  key <- function(z) sprintf("a%g_b%g_c%g_M%d", z$a, z$b, z$c, z$M_max)
  se$k <- key(se); cf <- PROTOCOL$sensitivity$configs; cf$k <- key(cf)
  body <- t(vapply(seq_len(nrow(cf)), function(i) { z <- se[se$k == cf$k[i], ]
    c(sprintf("%s & %g & %g & %g & %d", cf$substudy[i], cf$a[i], cf$b[i], cf$c[i], cf$M_max[i]), if (nrow(z)) c(ms(z$rmse), f1(mean(z$M_long)), f2(mean(z$wall))) else rep("--", 3)) }, character(4)))
  write_tab("tab_sensitivity.tex", c("Varied & $a_\\theta$ & $b_\\theta$ & $c$ & $M_{\\max}$", "RMSE", "Trees (long run)", "Time (s)"), body, "lllllccc",
            sprintf("Sensitivity on the Friedman design ($n=1500$, $\\sigma=1$, %d paired data sets; $M_{\\max}=1000$: first %d). Trees: posterior mean count from a separate 1000 + 25000 sweep chain.", PROTOCOL$sensitivity$reps, PROTOCOL$sensitivity$mmax1000_reps), "Tab:Sensitivity")
}

sc <- S("scaling")
if (!is.null(sc)) {
  cl <- unique(sc[, c("signal", "n")]); cl <- cl[order(match(cl$signal, names(SIG)), cl$n), ]
  body <- t(vapply(seq_len(nrow(cl)), function(i) { z <- sc[sc$signal == cl$signal[i] & sc$n == cl$n[i], ]
    c(sprintf("%s & %d", SIG[cl$signal[i]], cl$n[i]), vapply(PROTOCOL$scaling$methods, function(m) { q <- z[z$method == m, ]; if (nrow(q)) f1(mean(q$wall)) else "--" }, ""),
      vapply(PROTOCOL$scaling$methods, function(m) { q <- z[z$method == m, ]; if (nrow(q)) f3(mean(q$rmse)) else "--" }, ""), f1(mean(z$M[z$method == "TS"]))) }, character(8)))
  write_tab("tab_scaling.tex", c("Signal & $n$", paste("Time", LAB[PROTOCOL$scaling$methods]), paste("RMSE", LAB[PROTOCOL$scaling$methods]), "Trees"), body, "llccccccc",
            sprintf("Computing time (single-core seconds per fit) and test RMSE as $n$ grows, %d replications; Trees: SizeBART posterior mean count.", PROTOCOL$scaling$reps), "Tab:Scaling")
}

mo <- S("motivating")
if (!is.null(mo)) {
  r <- mo$rows; bv <- mo$bias_variance; mm <- unique(r$method); mm <- c(paste0("BART_", sort(as.integer(sub("BART_", "", grep("^BART_", mm, value = TRUE))))), "TS")
  body <- do.call(rbind, lapply(sort(unique(r$n)), function(n) t(vapply(mm, function(m) { z <- r[r$n == n & r$method == m, ]; b <- bv[bv$n == n & bv$method == m, ]
    c(sprintf("%d & %s", n, if (m == "TS") "SizeBART" else sub("BART_", "BART-", m)), f1(mean(z$M)), ms(z$rmse), f3(b$bias2), f3(b$variance), f2(mean(z$wall))) }, character(6)))))
  write_tab("tab_motivating.tex", c("$n$ & Method", "Trees", "RMSE", "Sq. bias", "Variance", "Time (s)"), body, "llccccc",
            sprintf("Motivating example (%d replications): test RMSE, integrated squared bias and variance of the posterior mean on a fixed grid of 2000 points, and time.", PROTOCOL$motivating$reps), "Tab:Motivating")
}

cv7 <- S("convergence")
if (!is.null(cv7)) {
  CN <- c(friedman_n1500_s1 = "Friedman", null_n1500_s1 = "Null")
  LN <- c(standard = "1", long = "5", longest = "20")
  fd <- cv7$f; cu <- cv7$count_unthinned
  body <- do.call(rbind, lapply(names(CN), function(cc) t(vapply(names(LN), function(L) {
    z <- fd[fd$cell == cc & fd$length == L, ]; u <- cu[cu$cell == cc & cu$length == L, ]
    c(sprintf("%s & %s", CN[[cc]], LN[[L]]), f2(mean(z$rhat_median)), f2(mean(z$rhat_q90)), f1(mean(z$ess_bulk_median)),
      f2(mean(z$chain_dev_over_sd_median)), f2(mean(u$rhat, na.rm = TRUE)), f1(mean(u$ess_bulk, na.rm = TRUE)), f2(mean(u$P_empty))) }, character(8)))))
  write_tab("tab_convergence.tex", c("Signal & Length", "$\\widehat R$ median", "$\\widehat R$ 90\\%", "Bulk ESS", "Chain deviation", "$\\widehat R$, count", "Bulk ESS, count", "P(empty)"),
            body, "llccccccc",
            sprintf("Convergence check (%d data sets per signal, four chains with dispersed starts; length as a multiple of the standard schedule, 1000 draws per chain). For $f(\\mathbf x)$: rank-normalized split-$\\widehat R$ (median and 90th percentile over test points), bulk effective sample size of the 4000 pooled draws (median), and the largest deviation of a chain mean from the pooled mean in pooled posterior standard deviations (median). Count: $\\widehat R$ and bulk effective sample size of $M_{\\mathrm{eff}}$ from the unthinned traces, and the posterior probability of the empty ensemble.", PROTOCOL_07$reps), "Tab:Convergence")
}
