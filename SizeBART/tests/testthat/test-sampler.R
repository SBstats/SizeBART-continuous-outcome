# Whole-chain tests of the compiled sampler (Algorithm 1): bookkeeping,
# reproducibility, the sigma^2-fixed and fixed-K modes, bin classes, and short
# versions of the G1 exactness checks (exact enumeration with every kernel and
# with each new kernel as the only one that changes M; likelihood-off prior
# recovery with Z_X < 1; Geweke).  Long versions: sampler_v2_loop/validation/.

friedman_small <- function(n = 150, seed = 1, round = FALSE) {
  set.seed(seed)
  X <- matrix(runif(n * 5), n, 5)
  if (round) X <- round(X * 4) / 4
  y <- 10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5] + rnorm(n)
  list(X = X, y = y)
}
check_debug <- function(fit, tol = 1e-8) {
  d <- fit$debug
  expect_lt(d[["max_R_err"]], tol); expect_equal(d[["segment_errs"]], 0); expect_equal(d[["struct_errs"]], 0)
  expect_lt(d[["Smu_err"]], tol); expect_equal(d[["Nleaf_err"]], 0); expect_lt(d[["S_cache_err"]], tol)
  expect_lt(d[["scan_R_err"]], tol); expect_lt(d[["scan_partner_err"]], 1e-7)
}

test_that("running residual, segments, counts, N_leaf, S_mu and the S_jb cache stay exact (all kernels)", {
  d <- friedman_small()
  Xt <- matrix(runif(30 * 5), 30, 5)
  for (ctl in list(SizeBART_control(debug.check = TRUE, H.A = 100L),
                   SizeBART_control(debug.check = TRUE, table.max = 0, H.A = 100L),       # no bivariate table
                   SizeBART_control(debug.check = TRUE, H = 30L, H.p = 20L, omega.g = 1, H.A = 300L),
                   SizeBART_control(debug.check = TRUE, H.S = 4L, omega.g = 0, H.A = 50L, H.T = 3L),
                   SizeBART_control(debug.check = TRUE, rho = c(0.3, 0.3, 0, 0.4), H.T = 2L, H.A = 50L, fused = FALSE))) {
    fit <- SizeBART(d$X, d$y, Xt, n.iter = 50L, n.burn = 50L, verbose = FALSE, seed = 2, control = ctl)
    check_debug(fit)
    a <- fit$accept
    expect_gt(a[["birth_single_acc"]] + a[["birth_stump_acc"]] + a[["birth_deep_acc"]], 0)
    expect_gt(a[["extract_acc"]] + a[["absorb_acc"]], 0)
    expect_gt(a[["redraw_moved"]], 0)
  }
  # bin classes (rounded covariates): same checks with compression on
  dr <- friedman_small(200, round = TRUE)
  fit <- SizeBART(dr$X, dr$y, Xt, n.iter = 50L, n.burn = 50L, verbose = FALSE, seed = 2,
                control = SizeBART_control(debug.check = TRUE, compress = TRUE, omega.g = 1, H.A = 50L))
  expect_true(fit$compressed); expect_lt(fit$n_rows, 200)
  check_debug(fit)
  expect_equal(dim(fit$f_train_samples), c(50L, 200L))
})

test_that("set.seed / seed reproduce a run exactly; stored draws have the documented shapes", {
  d <- friedman_small(80)
  Xt <- matrix(runif(20 * 5), 20, 5)
  f1 <- SizeBART(d$X, d$y, Xt, M.max = 50L, n.iter = 30L, n.burn = 20L, thin = 2L, verbose = FALSE, seed = 9)
  f2 <- SizeBART(d$X, d$y, Xt, M.max = 50L, n.iter = 30L, n.burn = 20L, thin = 2L, verbose = FALSE, seed = 9)
  expect_identical(f1$f_test_samples, f2$f_test_samples)
  expect_identical(f1$M_eff_samples, f2$M_eff_samples)
  expect_equal(dim(f1$f_test_samples), c(30L, 20L))
  expect_equal(dim(f1$w_samples), c(30L, 50L))
  expect_equal(rowSums(f1$w_samples), f1$M_eff_samples)
  expect_length(f1$M_trace, 20L + 30L * 2L)
  expect_true(all(f1$theta_samples > 0 & f1$theta_samples < 1))
  f3 <- SizeBART(d$X, d$y, d$X[1:10, ], M.max = 50L, n.iter = 10L, n.burn = 5L, verbose = FALSE, seed = 4)
  expect_equal(f3$f_test_samples, f3$f_train_samples[, 1:10], tolerance = 1e-10)
})

test_that("the lazy single-split death decision and the RB accumulators leave the chain unchanged", {
  d <- friedman_small(120)
  a <- SizeBART(d$X, d$y, M.max = 60L, n.iter = 600L, n.burn = 40L, verbose = FALSE, seed = 5)
  b <- SizeBART(d$X, d$y, M.max = 60L, n.iter = 600L, n.burn = 40L, verbose = FALSE, seed = 5,
              control = SizeBART_control(lazy.death = FALSE))
  c <- SizeBART(d$X, d$y, M.max = 60L, n.iter = 600L, n.burn = 40L, verbose = FALSE, seed = 5,
              control = SizeBART_control(rb = FALSE))
  # identical decisions; values agree to rounding (the exact path may fold the
  # scalar residual offset at a different time)
  expect_identical(a$M_trace, b$M_trace); expect_equal(a$sigma2_samples, b$sigma2_samples, tolerance = 1e-10)
  expect_identical(a$M_trace, c$M_trace); expect_equal(a$f_train_samples, c$f_train_samples, tolerance = 1e-10)
  expect_gt(a$accept[["death_single_lazy_rej"]], 0)
  expect_equal(sum(a$rb_pmf), 1, tolerance = 1e-10)
  expect_null(c$rb_pmf)
  # Remark (g) estimate (bound-first deaths) against the direct evaluation of a_d
  # on the same chain: same decisions, estimates agree within their MC error
  ka <- a$rb$K_RB; kb <- b$rb$K_RB
  expect_equal(ka, kb)
  expect_lt(max(abs(a$rb_pmf - b$rb_pmf)), 0.05)
})

test_that("fused and unfused leaf-sum order: identical decisions, same values to rounding", {
  d <- friedman_small(150, seed = 4)
  for (ctl in list(list(), list(H.T = 3L), list(rho = c(0.3, 0.3, 0, 0.4), H.T = 2L), list(rho = c(0.25, 0.25, 0.5)))) {
    ca <- do.call(SizeBART_control, c(ctl, list(fused = TRUE))); cb <- do.call(SizeBART_control, c(ctl, list(fused = FALSE)))
    a <- SizeBART(d$X, d$y, d$X[1:20, ], M.max = 60L, n.iter = 100L, n.burn = 50L, verbose = FALSE, seed = 11, control = ca)
    b <- SizeBART(d$X, d$y, d$X[1:20, ], M.max = 60L, n.iter = 100L, n.burn = 50L, verbose = FALSE, seed = 11, control = cb)
    expect_identical(a$M_trace, b$M_trace)
    dec <- !grepl("^rows_", names(a$accept))       # decision counters; rows_* count data traffic
    expect_identical(a$accept[dec], b$accept[dec])
    expect_lt(a$accept[["rows_leaf_sums"]], b$accept[["rows_leaf_sums"]])
    expect_equal(a$f_train_samples, b$f_train_samples, tolerance = 1e-9)
    expect_equal(a$sigma2_samples, b$sigma2_samples, tolerance = 1e-9)
  }
})

test_that("sigma2.fixed holds sigma^2 at the given value; fixed-K mode keeps M at M.init", {
  d <- friedman_small(80)
  fit <- SizeBART(d$X, d$y, M.max = 30L, n.iter = 20L, n.burn = 10L, verbose = FALSE, seed = 1, sigma2.fixed = 0.7)
  expect_true(all(fit$sigma2_samples == 0.7))
  fit <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 20L, n.burn = 5L, verbose = FALSE, seed = 1,
                control = SizeBART_control(H = 0L, eps.p = 1, M.init = 40L))
  expect_true(all(fit$M_trace == 40L))
})

test_that("bin classes: compressed and uncompressed runs give the same chain (Lemma BinClass)", {
  d <- friedman_small(240, seed = 3, round = TRUE)
  a <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 100L, n.burn = 0L, verbose = FALSE, seed = 8,
              control = SizeBART_control(compress = TRUE))
  b <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 100L, n.burn = 0L, verbose = FALSE, seed = 8,
              control = SizeBART_control(compress = FALSE))
  expect_true(a$compressed); expect_false(b$compressed)
  # same decisions except where a log ratio lies within rounding error of log U
  agree <- mean(a$M_trace == b$M_trace)
  expect_gt(agree, 0.95)
  k <- which(a$M_trace != b$M_trace)[1]; k <- if (is.na(k)) 100L else k - 1L
  expect_equal(a$sigma2_samples[seq_len(k)], b$sigma2_samples[seq_len(k)], tolerance = 1e-8)
  expect_equal(a$f_train_samples[seq_len(k), ], b$f_train_samples[seq_len(k), ], tolerance = 1e-8)
})

run_enum <- function(ecfg, y, ctl, iter, seed, Ms = 0:ecfg$Mmax) {
  ex <- enum_posterior(ecfg, y - mean(y), mean(y), Ms = Ms)
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = iter, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = seed, store.w = FALSE, control = ctl)
  c(vapply(Ms, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1)),
    vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
    (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
}

test_that("chain matches the exact posterior of a small problem with Z_X < 1 (all kernels on)", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  expect_lt(enum_trees(ecfg)$Z, 1)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  z <- run_enum(ecfg, y, SizeBART_control(H.A = 20L), 150000L, 3)
  expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
})

test_that("exact posterior with the cut-point redraw: rho_Q > 0 with H_T = 1 and 3, and rho_C = 0", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  for (ctl in list(SizeBART_control(rho = c(0.2, 0.2, 0.1, 0.5), H.T = 3L),
                   SizeBART_control(rho = c(0.3, 0.3, 0, 0.4), H.T = 1L))) {
    z <- run_enum(ecfg, y, ctl, 120000L, 6)
    expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
  }
})

test_that("exact posterior with graft--ungraft or absorb--extract as the only kernel changing M", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  # coin always on (eps.p = 0, verification only); these kernels cannot reach
  # M = 0 from M >= 1, so the target is the posterior restricted to M >= 1
  gu <- suppressWarnings(SizeBART_control(H = 0L, H.S = 0L, H.A = 0L, H.p = 4L, omega.g = 1, eps.p = 0, M.init = 1L))
  ae <- suppressWarnings(SizeBART_control(H = 0L, H.S = 0L, H.p = 0L, H.A = 4L, eps.p = 0, M.init = 1L))
  for (ctl in list(gu, ae)) {
    z <- run_enum(ecfg, y, ctl, 150000L, 4, Ms = 1:ecfg$Mmax)
    expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
  }
})

test_that("likelihood off: M ~ BB exactly, tree sizes ~ pi_X with Z_X < 1, mu | M ~ N(0, sigma_mu^2/M)", {
  skip_on_cran()
  X <- matrix(rep((1:8) / 9, each = 2), 16, 1)
  cfg <- ref_make_cfg(X = X, ncut = 100, nmin = 3, seed = 1)
  et <- enum_trees(cfg); expect_lt(et$Z, 0.99)
  K <- vapply(et$trees, ref_nleaves, numeric(1)); pK <- tapply(exp(et$lpR - log(et$Z)), pmin(K, 4), sum)
  Mmax <- 6; a <- 1.5; b <- 2.5; smu2 <- 1.7
  prm <- SizeBART:::ts_params(Mmax, a, b, 0.95, 2, smu2, 3, 0.4, sigma2.init = 1,
                            control = SizeBART_control(lik.off = TRUE))
  set.seed(1)
  res <- SizeBART:::.ts_run(cfg$data, prm, numeric(16), 1000L, 20000L, 5L, FALSE, FALSE, FALSE, FALSE)
  bb <- exp(sapply(0:Mmax, ref_logBB, Mmax = Mmax, a = a, b = b))
  zM <- vapply(0:Mmax, function(m) { x <- as.numeric(res$M == m); (mean(x) - bb[m + 1]) / bm_se(x) }, numeric(1))
  expect_true(all(abs(zM) < 4.5), info = paste(round(zM, 2), collapse = " "))
  lh <- res$leaf_hist[2:5]; lh[4] <- sum(res$leaf_hist[5:64]); lh <- lh / sum(lh)
  expect_equal(as.numeric(lh), as.numeric(pK), tolerance = 0.02)
  ok <- res$M > 0
  u <- res$Smu[ok] * res$M[ok] / (smu2 * res$Nleaf[ok])
  expect_lt(abs(mean(u) - 1) / bm_se(u), 4.5)
})

test_that("Geweke: successive-conditional simulation reproduces the prior of (M, sigma^2)", {
  skip_on_cran()
  set.seed(3); n <- 30; X <- matrix(runif(n * 2), n, 2)
  Mmax <- 6; a <- 1; b <- 1
  fit <- SizeBART(X, rnorm(n), X[1:2, ], M.max = Mmax, a.theta = a, b.theta = b, sigma_mu2 = 1, lambda = 0.5, n.min = 3L,
                n.iter = 12000L, n.burn = 500L, thin = 3L, verbose = FALSE, seed = 2, store.w = FALSE,
                control = SizeBART_control(geweke = TRUE, H.S = 2L))
  bb <- exp(sapply(0:Mmax, ref_logBB, Mmax = Mmax, a = a, b = b))
  zM <- vapply(0:Mmax, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - bb[m + 1]) / bm_se(x) }, numeric(1))
  expect_true(all(abs(zM) < 4.5), info = paste(round(zM, 2), collapse = " "))
  q <- as.numeric(1 / fit$sigma2_samples <= qgamma(0.5, 1.5, 0.75))
  expect_lt(abs(mean(q) - 0.5) / bm_se(q), 4.5)
  # f at a test point: mu_0 + trees, prior mean 0 and second moment sigma_int2 + sigma_mu^2 P(M >= 1)
  # (f_test is reported + y_bar of the initial Y; SizeBART 0.0.0 includes the intercept mu_0 ~ N(0, sigma_int2))
  f1 <- fit$f_test_samples[, 1] - fit$y_bar
  expect_lt(abs(mean(f1)) / bm_se(f1), 4.5)
  expect_lt(abs(mean(f1^2) - (1 - bb[1]) - fit$sigma_int2) / bm_se(f1^2), 4.5)
  u0 <- fit$mu0_samples^2
  expect_lt(abs(mean(u0) - fit$sigma_int2) / bm_se(u0), 4.5)
})

test_that("without the intercept the chain matches the exact posterior of the model without the intercept", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  ex <- enum_posterior(ecfg, y - mean(y), mean(y), sigma_int2 = NULL)
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = 100000L, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = 4, store.w = FALSE, intercept = FALSE)
  z <- c(vapply(0:ecfg$Mmax, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1)),
         vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
         (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
  expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
})
