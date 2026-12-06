#!/usr/bin/env Rscript
# =============================================================================
# Compact numerical record of the exact-posterior and Geweke checks of SizeBART >= 0.0.0 (Appendix C, Table
# "Tab:Validation"). Uses the exact enumeration of the package tests
# (../SizeBART/tests/testthat/helper-enumerate.R): n = 8 points on one covariate, n.min = 2, M_max = 3, Z_X < 1, so
# every ensemble can be listed and the posterior of (M_eff, f, sigma^2) is computed exactly (sigma^2 on a fine grid).
# Each configuration runs one chain; z = (MCMC mean - exact value) / batch-means standard error.
#   R_LIBS=../Rlib_SizeBART Rscript enumeration_checks.R
# Output: results/enumeration_checks.txt, results/tab_validation.tex
# =============================================================================
suppressPackageStartupMessages({ library(SizeBART); library(parallel) })
stopifnot(packageVersion("SizeBART") >= "0.0.0")
`%||%` <- function(a, b) if (is.null(a)) b else a
td <- file.path("..", "SizeBART", "tests", "testthat")
for (f in c("helper-reference.R", "helper-enumerate.R")) sys.source(file.path(td, f), envir = globalenv())
ecfg <- enum_cfg(n = 8)
set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
Z <- enum_trees(ecfg)$Z
cat(sprintf("enumeration problem: n = 8, M_max = %d, %d tree structures, Z_X = %.4f\n", ecfg$Mmax, length(enum_trees(ecfg)$trees), Z))

run1 <- function(cf) {
  Ms <- cf$Ms %||% 0:ecfg$Mmax
  ex <- enum_posterior(ecfg, y - mean(y), mean(y), Ms = Ms, sigma_int2 = if (isFALSE(cf$intercept)) NULL else (diff(range(y)) / 4)^2)
  t0 <- proc.time()[["elapsed"]]
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = cf$iter, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = cf$seed, store.w = FALSE, intercept = !isFALSE(cf$intercept), control = cf$ctl)
  zM <- vapply(Ms, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1))
  zf <- vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1))
  zs <- (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples)
  pm <- vapply(Ms, function(m) mean(fit$M_eff_samples == m), 0)
  data.frame(config = cf$name, kernels = cf$kernels, draws = cf$iter, n_checked = length(zM) + 4L,
             maxz_count = max(abs(zM)), maxz_f_sigma = max(abs(c(zf, zs))), tv_count = 0.5 * sum(abs(pm - ex$pM[Ms + 1])),
             exact_pM = paste(sprintf("%.3f", ex$pM[Ms + 1]), collapse = "/"), mcmc_pM = paste(sprintf("%.3f", pm), collapse = "/"),
             seconds = proc.time()[["elapsed"]] - t0, stringsAsFactors = FALSE)
}
cfgs <- list(
  list(name = "Complete default sampler", kernels = "all", ctl = SizeBART_control(), iter = 150000L, seed = 11),
  list(name = "Birth--death only", kernels = "BD", ctl = SizeBART_control(H.S = 0L, H.p = 0L), iter = 150000L, seed = 12),
  list(name = "Birth--death and in-scan stump", kernels = "BD, S", ctl = SizeBART_control(H.p = 0L), iter = 150000L, seed = 13),
  list(name = "Birth--death, in-scan stump, plain partner", kernels = "BD, S, P", ctl = SizeBART_control(omega.g = 0), iter = 150000L, seed = 14),
  list(name = "Graft--ungraft only ($M\\ge1$)", kernels = "GU", Ms = 1:3,
       ctl = suppressWarnings(SizeBART_control(H = 0L, H.S = 0L, H.A = 0L, H.p = 4L, omega.g = 1, eps.p = 0, M.init = 1L)), iter = 150000L, seed = 15),
  list(name = "In-scan stump only ($M\\ge1$)", kernels = "S", Ms = 1:3,
       ctl = suppressWarnings(SizeBART_control(H = 0L, H.p = 0L, H.A = 0L, eps.p = 0, H.S = 2L, M.init = 1L)), iter = 150000L, seed = 16),
  list(name = "Default without warm-up and internal redraw", kernels = "all", ctl = SizeBART_control(H.I = 0, warm.frac = 0), iter = 150000L, seed = 17),
  list(name = "Cut-point redraw, no change move", kernels = "all", ctl = SizeBART_control(rho = c(0.3, 0.3, 0, 0.4)), iter = 150000L, seed = 18),
  list(name = "Model without the intercept", kernels = "all", intercept = FALSE, ctl = SizeBART_control(), iter = 150000L, seed = 19),
  list(name = "Fixed size, $m=2$", kernels = "none", Ms = 2L, ctl = SizeBART_control(ensemble = "fixed", M.fixed = 2L), iter = 100000L, seed = 20)
)
res <- do.call(rbind, mclapply(cfgs, run1, mc.cores = 4L, mc.preschedule = FALSE))

# Geweke: successive-conditional simulation (data redrawn each sweep) must reproduce the prior
set.seed(3); n <- 30; Xg <- matrix(runif(n * 2), n, 2); Mmax <- 6; a <- 1; b <- 1
g <- SizeBART(Xg, rnorm(n), Xg[1:2, ], M.max = Mmax, a.theta = a, b.theta = b, sigma_mu2 = 1, lambda = 0.5, n.min = 3L,
            n.iter = 12000L, n.burn = 500L, thin = 3L, verbose = FALSE, seed = 2, store.w = FALSE,
            control = SizeBART_control(geweke = TRUE, H.S = 2L))
bb <- exp(sapply(0:Mmax, ref_logBB, Mmax = Mmax, a = a, b = b))
zM <- vapply(0:Mmax, function(m) { x <- as.numeric(g$M_eff_samples == m); (mean(x) - bb[m + 1]) / bm_se(x) }, numeric(1))
q <- as.numeric(1 / g$sigma2_samples <= qgamma(0.5, 1.5, 0.75)); f1 <- g$f_test_samples[, 1] - g$y_bar; u0 <- g$mu0_samples^2
zo <- c((mean(q) - 0.5) / bm_se(q), mean(f1) / bm_se(f1), (mean(f1^2) - (1 - bb[1]) - g$sigma_int2) / bm_se(f1^2),
        (mean(u0) - g$sigma_int2) / bm_se(u0))
pm <- vapply(0:Mmax, function(m) mean(g$M_eff_samples == m), 0)
res <- rbind(res, data.frame(config = "Geweke test (prior of $M_{\\mathrm{eff}}$, $\\sigma^2$, $f$, $\\mu_0$)", kernels = "all",
  draws = 12000L, n_checked = length(zM) + 4L, maxz_count = max(abs(zM)), maxz_f_sigma = max(abs(zo)), tv_count = 0.5 * sum(abs(pm - bb)),
  exact_pM = "prior", mcmc_pM = "", seconds = NA, stringsAsFactors = FALSE))

dir.create("results", showWarnings = FALSE)
sink("results/enumeration_checks.txt")
cat("enumeration_checks.R  ", format(Sys.time()), "  SizeBART", as.character(packageVersion("SizeBART")), "\n")
cat("Exact posterior of a small problem (n = 8, M_max = 3, Z_X =", round(Z, 4), ") and a Geweke test; |z| < 4.5 is the test threshold\n\n")
print(res, row.names = FALSE, digits = 3); sink()
print(res[, c("config", "draws", "n_checked", "maxz_count", "maxz_f_sigma", "tv_count")], row.names = FALSE, digits = 3)
lines <- with(res, sprintf("%s & %s & %s & %d & %s & %.2f & %.3f \\\\", config, kernels, format(draws, big.mark = ","), n_checked,
                            ifelse(is.finite(maxz_count), sprintf("%.2f", maxz_count), "--"), maxz_f_sigma, tv_count))
writeLines(c("\\begin{tabular}{llrrccc}", "\\toprule",
             "Configuration & Count moves & Draws & Checks & $\\max|z|$, count & $\\max|z|$, $f$ and $\\sigma^2$ & TV, count \\\\",
             "\\midrule", lines, "\\bottomrule", "\\end{tabular}"), "results/tab_validation.tex")
